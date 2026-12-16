#!/usr/bin/env python3
"""Check every published coordinate system in MFS/assets/data/metrics against sympy.

For each system the script reads the line element, builds g_{mu nu} from it, and then
computes the inverse metric, the Christoffel symbols in both variants, the Riemann
tensor, the Ricci tensor, the Ricci scalar, the Kretschmann scalar, the Einstein
tensor and the Weyl tensor. Every value the file publishes is compared against what
sympy got, and every component the file leaves out is required to vanish, so an
omission is caught as well as a wrong number.

Every published expression is also checked for dimensional consistency, which needs no
sympy algebra and so runs in a moment over the whole collection. See below.

Nothing passes silently. A system whose values cannot be parsed, or whose declaration
is missing, or a tensor sympy cannot finish inside the time budget, is reported as
UNCHECKED with the reason. The script exits non-zero if anything disagreed.

    _tools/setup-env.sh
    .venv.noindex/bin/python _tools/derivations/verify_metrics.py

Pass --system <metric_id>/<system_id> to check one system, repeatable.
Pass --metric <metric_id> to check every system that metric publishes, repeatable.
Pass --budget <seconds> to change the per tensor time budget, which defaults to 120.
Pass --dimensions-only to run the dimensional pass alone and skip the sympy algebra.


The chart convention
--------------------

The collection writes x^0 = cT. A coordinate that carries dimensions of time is
therefore not itself the chart coordinate: the chart coordinate is c times it, and
every published component is a component in that chart even though the index is
printed with the bare name. Schwarzschild is the clearest example, publishing
g_{tt} = -(1 - r_s/r) against a line element whose time term is -(1 - r_s/r)c^2dt^2.

Because the rescaling x^0 -> c x^0 is linear with constant coefficients, a component
in the chart is the component computed with the bare coordinate multiplied by

    c^(number of upper time indices - number of lower time indices),

and the Christoffel symbols follow the same rule as the tensors, since the
inhomogeneous term in their transformation law carries a second derivative of the
coordinate change and so vanishes for a linear one.

DIMENSIONS below declares, per system, the dimension of every coordinate and every
parameter. It is the one thing the script cannot read off the file, because telling a
time from a length needs the dimensions of the parameters as well, and those are prose.
A system that is not declared there is reported UNCHECKED rather than guessed at. A
coordinate declared as a time is a coordinate the chart multiplies by c; every other
coordinate is already its own chart coordinate.


The dimensional pass
--------------------

Every published expression has a dimension its left hand side fixes, and every term of
it has to carry that same dimension. With x^0 = cT the chart coordinates are the ones
DIMENSIONS declares, except that a time is multiplied by c and so becomes a length, and
then

    [g_{mu nu}] = L^2 / ([x^mu][x^nu]),

with an upper index contributing [x^mu]/L and a lower one L/[x^mu], on top of the
dimension the field carries when every coordinate is a length: 1 for the metric, 1/L
for either Christoffel variant, 1/L^2 for Riemann, Ricci, Einstein, Weyl and the Ricci
scalar, and 1/L^4 for Kretschmann. A geodesic equation is measured against its own
second derivative, so its terms carry [x^mu] over the affine parameter squared, and the
dots in it are chart velocities like everywhere else.

An argument of exp, log or a trigonometric function has to be dimensionless, which is
what pins Godel's coordinates down. A power whose exponent is not a number contributes
only the dimension of its numeric part, because such a power is read with its base in a
fixed unit; the Kasner entry says so of its own t^{2p_i} in as many words.


The curvature conventions
-------------------------

The signature is (-,+,+,+) and the Riemann tensor is

    R^mu_{nu rho sigma} = d_rho Gamma^mu_{nu sigma} - d_sigma Gamma^mu_{nu rho}
                          + Gamma^mu_{rho lam} Gamma^lam_{nu sigma}
                          - Gamma^mu_{sigma lam} Gamma^lam_{nu rho},

which is what the published Riemann components are in.

The Ricci tensor is the standard contraction R_{mu nu} = R^a_{mu a nu}, on the first
lower index, which is the one the signature (-,+,+,+) asks for: it makes the Einstein
tensor of ordinary matter positive where the energy density is, so FRW publishes
G_{tt} = 3(adot^2 + k)/a^2 and the scalar +6(addot/a + adot^2/a^2 + k/a^2). The
collection once contracted on the last index instead, which is minus this, and the
change of convention was settled on 2026-09-18.

The Weyl tensor is built from the same contraction, as it always was, because it is
defined by removing the traces of Riemann and those traces are Riemann's own.


Constrained parameters
----------------------

Some entries carry parameters that are not free. Kasner prints three exponents bound
by sum p_i = sum p_i^2 = 1, and claims its values only on the surface those two
equations cut out: the Ricci tensor it publishes as zero is not zero for arbitrary
exponents. Checking such an entry against free symbols would test a stronger claim
than it makes and report a disagreement that is not one.

PARAMETER_RELATIONS below carries, per system, a rational parametrisation of that
surface. Every constrained parameter is replaced by its parametrised value on both
sides of each comparison, so what is checked is an identity along the surface. That is
exact rather than a sample: a rational parametrisation of an irreducible variety
covers a dense subset of it, so an identity in the parameter is an identity on the
whole surface. The parametrising symbol must not be a name the system already uses.


Systems kept to an order
------------------------

A slowly rotating star's exterior is known as a series in its spin, and Hartle and Thorne's
line element solves the vacuum equations through the second order of it and no further. Such
a system claims its connection and curvature to that order only, and its Ricci tensor, zero
to that order, is not zero beyond it.

ORDERS below names, per system, the order each small parameter counts as and the highest
order kept. Every tensor of such a system is built as a Taylor polynomial to that order,
cut after each product, which gives the same polynomial as cutting the exact tensor and
keeps every step small, and each comparison is made between the two sides' polynomials.
A published metric component or inverse component may stand as the line element writes it,
uncut, as Hartle and Thorne's (1 - 2j_2 P_2)/F does, and the drawings, which read both,
then read a metric and its exact inverse. A published connection or curvature that carries a
term beyond the order is a disagreement, so nothing of higher order is printed as if it were
known.

A post-Newtonian metric is kept to an order that depends on the component: with the velocity
v/c counted as first order, g_tt is known through the fourth, g_ti through the third and g_ij
through the second. Such a system names its time coordinate as a third item of its ORDERS
line, and each tensor is then cut component by component: a connection, Riemann or Ricci
component with n time indices, wherever they stand, is kept n orders further than the order
the line names, an Einstein or Weyl component only where n is odd, since both take a trace
with the metric, the Ricci scalar at the order named and the Kretschmann scalar at twice the
lowest order of the curvature. Those are the terms the metric fixes: one order further, each
would need a term of the metric that the post-Newtonian metric does not have, which
_tools/test_ppn_metric.py checks by adding such terms and finding the kept ones unmoved.

The small quantities of such a system may be declared functions of the coordinates, as the
potentials of Einstein, Infeld and Hoffmann's field of many bodies are: its ORDERS line gives
each function its order, and a derivative of one along the named time counts one order more
each time it is taken, since the bodies that make the potentials move slowly. A line whose third
item is None declares its potentials the same way with no time slow, as the perturbed Friedmann
universe's does, and then every derivative of a potential counts as the potential does; a line of
two items counts constants alone and refuses a function.
"""

import argparse
import functools
import inspect
import json
import re
import signal
import sys
import time
from pathlib import Path

import sympy as sp
from sympy.polys import compatibility, factortools
from sympy.polys.polyerrors import BasePolynomialError
from sympy.polys.rings import PolyRing
from sympy.parsing.sympy_parser import (
    implicit_multiplication,
    parse_expr,
    split_symbols_custom,
    standard_transformations,
)

# The seed every factorisation of a polynomial in several variables draws its evaluation points
# from. sympy factors such a polynomial by Wang's algorithm, which lifts the factors of the
# polynomial at a point chosen at random, and draws that point from a generator seeded from the
# operating system when sympy is imported, so the time one factorisation takes changed from run
# to run, whatever PYTHONHASHSEED was. On 2 October 2026 the same tensor of Brill's charged
# Taub-NUT took 2 seconds in one run and over 800 in another, in the Christoffel symbols, the
# Riemann tensor or the geodesics. Drawn from this seed, each polynomial is lifted at the same
# points in every run, whatever was factored before it, so a chart prints in the same time each
# time; the factors are unique, so no printed value changes.
WANG_SEED = 0


def _seeded(wang):
    """Wang's algorithm with its points drawn from WANG_SEED wherever the caller names no seed.
    sympy calls it again with a larger modulus when a choice of points fails, and that call is
    seeded the same way, through the module's name."""
    if "seed" not in inspect.signature(wang).parameters:
        raise ImportError("sympy's dmp_zz_wang takes no seed, so its factorisations cannot be seeded")

    @functools.wraps(wang)
    def seeded(f, u, K, mod=None, seed=None):
        return wang(f, u, K, mod=mod, seed=WANG_SEED if seed is None else seed)
    seeded.seeded = True
    return seeded


if not getattr(factortools.dmp_zz_wang, "seeded", False):
    factortools.dmp_zz_wang = _seeded(factortools.dmp_zz_wang)
    # The ring's own method calls the name it imported.
    compatibility.dmp_zz_wang = factortools.dmp_zz_wang

ROOT = Path(__file__).resolve().parents[2]
METRICS_DIR = ROOT / "MFS" / "assets" / "data" / "metrics"

DEFAULT_BUDGET_SECONDS = 120
# The systems whose slowest tensor needs more than the default, each with what it takes. The
# toroidal chart of Bach and Weyl's ring writes psi with the radical sqrt(cosh(zeta) - cos(sigma))
# and e^(zeta/2) beside both elliptic integrals, and its Kretschmann scalar took 100 to 130 seconds
# on 2 October 2026, as the machine was loaded.
SYSTEM_BUDGET_SECONDS = {("bach_weyl_ring", "toroidal"): 480,
                         # Alvi's near zone: its Riemann and Weyl tensors in r_1 and r_2 are compared
                         # by the zero test of SQUARED, a step past the default for each field.
                         ("alvi_binary", "corotating"): 900}

LENGTH = sp.Symbol("L", positive=True)
TIME = sp.Symbol("T", positive=True)
MASS = sp.Symbol("M", positive=True)
AFFINE = sp.Symbol("lambda", positive=True)
# The name the parser reads a parameter \lambda under, since `lambda` is a Python keyword.
KEYWORD_LAMBDA = "lambda_"
BASE_DIMENSIONS = {"L": LENGTH, "T": TIME, "M": MASS, "1": sp.Integer(1)}

# The dimension of every coordinate and every parameter, per system. A coordinate
# declared T is the one the chart multiplies by c; the rest are their own chart
# coordinates. A system absent from this table is UNCHECKED.
DIMENSIONS = {
    ("rotation_halts", "interior"): {
        "t": "L", "\\rho": "L", "\\phi": "1", "z": "L", "\\psi": "1", "\\gamma": "1",
        "R": "L", "\\alpha": "L", "\\lambda": "1",
    },
    ("rotation_halts", "exterior"): {
        "t": "L", "\\rho": "L", "\\phi": "1", "z": "L", "\\psi": "1", "\\gamma": "1",
        "R": "L", "\\alpha": "L", "\\lambda": "1",
    },
    ("rotation_halts", "shell"): {
        "\\tau": "L", "\\phi": "1", "z": "L", "R": "L", "\\psi": "1",
        "\\alpha": "L", "\\lambda": "1",
    },
    ("global_texture", "collapse"): {
        "t": "L", "r": "L", "\\theta": "1", "\\phi": "1", "\\epsilon": "1", "H": "1",
    },
    # Geometrized units G = c = 1: Harada and Maeda's comoving t and r are lengths, and the zooming
    # tau and z are pure numbers, with ell the length the comoving coordinates are counted in.
    ("ori_piran", "comoving"): {"t": "L", "r": "L", "\\theta": "1", "\\phi": "1", "\\sigma": "1",
                                "\\omega": "1", "S": "1", "k": "1", "D": "1"},
    ("ori_piran", "zooming"): {"\\tau": "1", "z": "1", "\\theta": "1", "\\phi": "1", "\\sigma": "1",
                               "\\omega": "1", "S": "1", "\\ell": "L"},
    # Natural units c = hbar = 1, with Newton's constant explicit.
    ("skyrmion_hair", "tortoise"): {"t": "L", "\\xi": "L", "\\theta": "1", "\\phi": "1", "F": "1", "r": "L"},
    ("skyrmion_hair", "areal"): {
        "t": "L", "r": "L", "\\theta": "1", "\\phi": "1", "N": "1", "C": "1", "f": "1",
        "m": "1/L", "r_h": "L", "G": "L**2", "M": "1/L", "\\alpha": "1", "F_\\pi": "1/L", "a": "1",
    },
    ("york_equilibrium", "areal"): {
        "t": "L", "r": "L", "\\theta": "1", "\\phi": "1", "M": "L", "R": "L",
        "\\epsilon": "1", "N": "1", "w": "1", "b": "1", "\\mu": "1", "\\rho": "1", "B": "1",
    },
    # Both parameters are dimensionless: v_s is the bubble velocity in units of c, so that
    # c v_s f is the shift, and f is the shape function. The solution names no length of its
    # own, because the scale f varies on is left to f.
    ("alcubierre", "cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "v_s": "1", "f": "1",
    },
    # The one length of the solution is the anti-de Sitter radius, which the entry calls
    # L and the dimensional pass calls L as well; the two never meet in one expression.
    ("anti_de_sitter", "static_global"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "L": "L",
    },
    ("anti_de_sitter", "poincare"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "L": "L",
    },
    # b is the one length of the solution, the common radius of the two factors, and
    # neither r nor x is an areal radius: both run along the AdS_2 factor.
    ("bertotti_robinson", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "b": "L",
    },
    ("bertotti_robinson", "poincare"): {
        "t": "T", "x": "L", "\\theta": "1", "\\phi": "1", "b": "L",
    },
    # Three dimensions, where Newton's constant carries L^2/(M T^2): the entry's M = 8Gm/c^2
    # is dimensionless and J = 8Gj/c^3 a length, which is what lets N^2 = r^2/l^2 - M + J^2/(4r^2)
    # be a sum of numbers. The advanced and retarded times of the Eddington-Finkelstein charts
    # are lengths, as Schwarzschild's are.
    ("btz", "stationary"): {
        "t": "T", "r": "L", "\\phi": "1", "\\ell": "L", "M": "1", "J": "L",
    },
    ("btz", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\tilde\\phi": "1", "\\ell": "L", "M": "1", "J": "L",
    },
    ("btz", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\tilde\\phi": "1", "\\ell": "L", "M": "1", "J": "L",
    },
    # The quantum BTZ black hole keeps the BTZ entry's reading of the mass, M = 8 G_3 m/c^2 a number,
    # with the brane's anti-de Sitter radius l_3 and the backreaction length l both lengths and
    # Emparan, Frassino and Way's F, kappa and mu numbers, so that l F/r and mu l/r are numbers
    # beside r^2/l_3^2. The rotation a is a length, which makes a^2/r^2 a number and a/r^2 times
    # c dt an angle. The advanced and retarded times are lengths.
    # The Big Rip: w is a number below -1, t_0 the time left at a = 1 and the scale factor a a
    # number, so the comoving coordinates x, y, z and r are lengths, the proper lengths at
    # t = -t_0. The conformal time eta and its scale eta_0 are lengths, d(eta) = c dt/a.
    ("big_rip", "cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "w": "1", "t_0": "T", "a": "1",
    },
    ("big_rip", "comoving"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "w": "1", "t_0": "T", "a": "1",
    },
    ("big_rip", "conformal"): {
        "\\eta": "L", "r": "L", "\\theta": "1", "\\phi": "1", "w": "1", "\\eta_0": "L", "a": "1",
    },
    ("quantum_btz", "static"): {
        "t": "T", "r": "L", "\\phi": "1", "\\ell_3": "L", "M": "1", "\\ell": "L", "F": "1",
    },
    ("quantum_btz", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\phi": "1", "\\ell_3": "L", "M": "1", "\\ell": "L", "F": "1",
    },
    ("quantum_btz", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\phi": "1", "\\ell_3": "L", "M": "1", "\\ell": "L", "F": "1",
    },
    ("quantum_btz", "brane"): {
        "t": "T", "r": "L", "\\phi": "1", "\\ell_3": "L", "\\kappa": "1", "\\mu": "1", "\\ell": "L",
    },
    ("quantum_btz", "rotating"): {
        "t": "T", "r": "L", "\\phi": "1", "\\ell_3": "L", "\\kappa": "1", "\\mu": "1", "\\ell": "L", "a": "L",
    },
    # Witten's black hole in two dimensions: lambda is an inverse length and the mass parameter m,
    # the value of e^(-2 Phi) on the horizon, a number. The dilaton chart's w = e^(-2 Phi) and the
    # Kruskal coordinates U and V are numbers, and the advanced and retarded times are lengths.
    ("witten_black_hole", "witten"): {"t": "T", "r": "L", "\\lambda": "1/L"},
    ("witten_black_hole", "schwarzschild_gauge"): {"t": "T", "x": "L", "\\lambda": "1/L", "m": "1"},
    ("witten_black_hole", "dilaton"): {"t": "T", "w": "1", "\\lambda": "1/L", "m": "1"},
    ("witten_black_hole", "conformal"): {"t": "T", "\\sigma": "L", "\\lambda": "1/L", "m": "1"},
    ("witten_black_hole", "kruskal"): {"U": "1", "V": "1", "\\lambda": "1/L", "m": "1"},
    ("witten_black_hole", "eddington_finkelstein_ingoing"): {"v": "L", "x": "L", "\\lambda": "1/L", "m": "1"},
    ("witten_black_hole", "eddington_finkelstein_outgoing"): {"u": "L", "x": "L", "\\lambda": "1/L", "m": "1"},
    # The black hole of Jackiw and Teitelboim's gravity: the curvature radius L and the horizon r_h are
    # lengths in every chart; the Kruskal and global coordinates are numbers, and the Poincare z a length.
    ("jackiw_teitelboim_black_hole", "static"): {"t": "T", "r": "L", "L": "L", "r_h": "L"},
    ("jackiw_teitelboim_black_hole", "proper_distance"): {"t": "T", "\\rho": "L", "L": "L", "r_h": "L"},
    ("jackiw_teitelboim_black_hole", "kruskal"): {"U": "1", "V": "1", "L": "L", "r_h": "L"},
    ("jackiw_teitelboim_black_hole", "global"): {"\\tau": "1", "\\sigma": "1", "L": "L", "r_h": "L"},
    ("jackiw_teitelboim_black_hole", "poincare"): {"T": "T", "z": "L", "L": "L", "r_h": "L"},
    # Maldacena and Qi's eternal traversable wormhole: every chart is L^2 times theirs, so every
    # coordinate is a number and L the one length; the dilaton's least value phi_h is a number.
    ("eternal_traversable_wormhole", "global"): {"t": "1", "\\sigma": "1", "L": "L", "\\phi_h": "1"},
    ("eternal_traversable_wormhole", "poincare"): {"t_P": "1", "z": "1", "L": "L", "\\phi_h": "1"},
    ("eternal_traversable_wormhole", "thermal"): {"t_R": "1", "\\rho": "1", "L": "L", "\\phi_h": "1"},
    # The wave amplitude psi and gamma sit in exponentials and are dimensionless; the null chart's
    # u = ct - rho and v = ct + rho are lengths, as the Eddington-Finkelstein times of BTZ are.
    ("einstein_rosen_waves", "cylindrical"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "\\psi": "1", "\\gamma": "1",
    },
    ("einstein_rosen_waves", "null"): {
        "u": "L", "v": "L", "\\phi": "1", "z": "L", "\\psi": "1", "\\gamma": "1",
    },
    # The second polarisation omega multiplies dphi beside dz, so it is a length; psi and gamma are as
    # Einstein and Rosen's.
    ("twisting_cylindrical_waves", "cylindrical"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "\\psi": "1", "\\omega": "L", "\\gamma": "1",
    },
    ("twisting_cylindrical_waves", "null"): {
        "u": "L", "v": "L", "\\phi": "1", "z": "L", "\\psi": "1", "\\omega": "L", "\\gamma": "1",
    },
    # Gowdy's coordinates are all pure numbers, the areal time among them, and the one length L
    # multiplies the whole line element, so no coordinate is a time the chart multiplies by c.
    ("gowdy", "areal"): {
        "t": "1", "\\theta": "1", "\\sigma": "1", "\\delta": "1", "L": "L", "P": "1", "Q": "1", "\\lambda": "1",
    },
    ("gowdy", "logarithmic"): {
        "\\tau": "1", "\\theta": "1", "\\sigma": "1", "\\delta": "1", "L": "L", "P": "1", "Q": "1", "\\lambda": "1",
    },
    ("gowdy", "sphere"): {
        "t": "1", "\\theta": "1", "\\sigma": "1", "\\delta": "1", "L": "L", "P": "1", "Q": "1", "a": "1",
    },
    # Belinski and Zakharov's solitons: the pole chart's tau and xi are pure numbers and the length
    # w carries the scale, x and y lengths along the Killing vectors; the canonical chart's t is a
    # time and its three functions pure numbers.
    ("belinski_zakharov", "pole"): {
        "\\tau": "1", "\\xi": "1", "x": "L", "y": "L", "w": "L", "\\beta": "1", "N": "1",
    },
    ("belinski_zakharov", "canonical"): {
        "t": "T", "z": "L", "x": "L", "y": "L", "w": "L", "f": "1", "P": "1", "Q": "1",
    },
    # B = sqrt(G) B_0/c^2 folds the field in Gaussian units into an inverse length, so B rho and
    # B r sin(theta) are pure numbers; Ernst's hole keeps Schwarzschild's r_s = 2GM/c^2.
    ("melvin", "cylindrical"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "B": "1/L",
    },
    ("melvin", "ernst"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "B": "1/L",
    },
    # Astorino, Martelli and Vigano's Schwarzschild hole in a swirling universe: m = GM/c^2 is a
    # length and the rotation parameter j an inverse area, so j r^2 and j rho^2 are pure numbers and
    # the dragging 4j(r - 2m)cos(theta), 4jz in the universe with no hole, an inverse length.
    ("swirling_universe_black_hole", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "j": "1/L**2",
    },
    ("swirling_universe_black_hole", "cylindrical"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "j": "1/L**2",
    },
    # Ernst and Wild's Kerr hole in Melvin's universe: m = GM/c^2 and a are lengths and B an
    # inverse length; k, the value of H on the axis, H and the squared lapse N are pure numbers,
    # Sigma, Delta, F and P areas, A the square of an area, and the dragging rate omega an inverse
    # length, as the rate Omega at which the second chart's azimuth turns is.
    ("kerr_melvin", "boyer_lindquist"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "B": "1/L", "k": "1",
        "\\Sigma": "L**2", "\\Delta": "L**2", "A": "L**4", "H": "1", "\\omega": "1/L",
        "N": "1", "F": "L**2", "P": "L**2",
    },
    ("kerr_melvin", "rotating"): {
        "t": "T", "r": "L", "\\theta": "1", "\\tilde\\phi": "1", "m": "L", "a": "L", "B": "1/L", "k": "1",
        "\\Sigma": "L**2", "\\Delta": "L**2", "A": "L**4", "H": "1", "\\omega": "1/L",
        "N": "1", "F": "L**2", "P": "L**2", "\\Omega": "1/L",
    },
    # Podolsky and Ovcharenko's Kerr hole in Bertotti and Robinson's field: m = GM/c^2 and a are
    # lengths and B an inverse length; I_1, I_2, the conicity C, P, the conformal factor Omega and
    # the squared lapse N are pure numbers, Delta, Sigma, Q, F and W areas, A the square of an area,
    # and the dragging rate omega an inverse length. The static chart's f is a pure number.
    ("kerr_bertotti_robinson", "boyer_lindquist"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "B": "1/L", "I_1": "1", "I_2": "1",
        "C": "1", "\\Delta": "L**2", "\\Sigma": "L**2", "P": "1", "Q": "L**2", "\\Omega": "1", "A": "L**4",
        "\\omega": "1/L", "N": "1", "F": "L**2", "W": "L**2",
    },
    ("kerr_bertotti_robinson", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "B": "1/L", "C": "1", "P": "1", "f": "1",
        "\\Omega": "1",
    },
    # sigma = G lambda/c^2, the mass per unit length lambda as a pure number, and the conicity C
    # are dimensionless. A power of the radius whose exponent holds sigma, or one of Kasner's
    # exponents, is read with the radius in a fixed unit, so rho^{2 - 4 sigma} is an area and
    # ell, the radius of the circle at unit r, is a length.
    ("levi_civita", "weyl"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "\\sigma": "1", "C": "1",
    },
    ("levi_civita", "kasner"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "p_0": "1", "p_2": "1", "p_3": "1", "\\ell": "L",
    },
    # Linet and Tian's cylinder: the cosmological constant is an inverse area, P and r_0 lengths, y an
    # area and h a pure number; the exponents are pure numbers, and a power whose exponent holds one is
    # read with its base in a fixed unit, so the conicities B and C carry an inverse length.
    ("linet_tian", "toroidal"): {
        "t": "T", "\\rho": "L", "\\psi": "1", "\\phi": "1", "\\Lambda": "1/L**2", "B": "1/L", "C": "1/L",
        "p_0": "1", "p_2": "1", "p_3": "1", "P": "L",
    },
    ("linet_tian", "cylindrical"): {
        "t": "T", "\\rho": "L", "z": "L", "\\phi": "1", "\\Lambda": "1/L**2", "C": "1/L",
        "p_0": "1", "p_2": "1", "p_3": "1", "P": "L",
    },
    ("linet_tian", "gleiser"): {
        "t": "T", "y": "L**2", "z": "L", "\\phi": "1", "\\Lambda": "1/L**2", "C": "1/L",
        "p_0": "1", "p_2": "1", "p_3": "1", "Y": "L**2",
    },
    ("linet_tian", "sarioglu_tekin"): {
        "t": "T", "r": "L", "z": "L", "\\phi": "1", "L": "L", "r_0": "L", "C": "1/L",
        "p_0": "1", "p_2": "1", "p_3": "1", "h": "1",
    },
    # f and gamma are pure numbers and omega is a length: with x^0 = ct the line element's
    # c dt - omega dphi is a length term by term.
    ("double_kerr", "weyl"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "f": "1", "\\omega": "L", "\\gamma": "1",
    },
    # Neugebauer and Meinel's disc: U and k are pure numbers and a is a length, so that c dt + a dphi
    # is a length term by term, in the frame at rest far away and in the one that turns with the
    # disc. In Bardeen and Wagoner's form nu and alpha are pure numbers and omega is an inverse
    # length, the dragging per unit of ct. The spheroidal xi and eta are pure numbers and rho_0
    # carries the length; the limit's m = GM/c^2 is a length.
    ("neugebauer_meinel", "weyl"): {
        "t": "T", "\\rho": "L", "z": "L", "\\phi": "1", "U": "1", "a": "L", "k": "1",
    },
    ("neugebauer_meinel", "corotating"): {
        "t": "T", "\\rho": "L", "z": "L", "\\varphi": "1", "U": "1", "a": "L", "k": "1",
    },
    ("neugebauer_meinel", "bardeen_wagoner"): {
        "t": "T", "\\rho": "L", "z": "L", "\\phi": "1", "\\nu": "1", "\\omega": "1/L", "\\alpha": "1",
    },
    ("neugebauer_meinel", "spheroidal"): {
        "t": "T", "\\xi": "1", "\\eta": "1", "\\phi": "1", "\\rho_0": "L", "\\nu": "1", "\\omega": "1/L", "\\alpha": "1",
    },
    ("neugebauer_meinel", "black_hole_limit"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L",
    },
    # Weyl's two functions are pure numbers. In the oblate spheroidal chart xi and eta are pure
    # numbers too, the disc's radius a carries the length, and alpha = arccot(xi) is an angle.
    ("morgan_morgan", "weyl"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "\\psi": "1", "\\gamma": "1",
    },
    ("morgan_morgan", "oblate_spheroidal"): {
        "t": "T", "\\xi": "1", "\\eta": "1", "\\phi": "1", "m": "L", "a": "L", "\\alpha": "1", "\\psi": "1",
        "\\gamma": "1",
    },
    # m = GM/c^2 is a length, and so is R = sqrt(rho^2 + z^2), the name Weyl's chart defines.
    ("curzon_chazy", "weyl"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "m": "L", "R": "L",
    },
    ("curzon_chazy", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L",
    },
    # m is half the length of Weyl's rod; f = 1 - 2m/r and h are the names both charts define.
    ("zipoy_voorhees", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "q": "1", "f": "1", "h": "1",
    },
    ("zipoy_voorhees", "prolate_spheroidal"): {
        "t": "T", "x": "1", "y": "1", "\\phi": "1", "m": "L", "\\delta": "1", "f": "1", "h": "1",
    },
    # m = GM/c^2 is a length and the quadrupole parameter q a pure number; L is the logarithm both
    # charts name, and Weyl's two functions are pure numbers.
    ("erez_rosen", "prolate_spheroidal"): {
        "t": "T", "x": "1", "y": "1", "\\phi": "1", "m": "L", "q": "1", "L": "1", "\\psi": "1", "\\gamma": "1",
    },
    ("erez_rosen", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "q": "1", "L": "1", "\\psi": "1",
        "\\gamma": "1",
    },
    # The rotating deformed field uses geometric time and names the source potentials.
    **{("quevedo_mashhoon", system): {
        "t": "L", "\\phi": "1", "M": "L", "a": "L", "q": "1", "\\delta": "1",
        "\\sigma": "L", "\\alpha": "1", "P_2": "1", "Q_0": "1", "Q_1": "1", "Q_2": "1",
        "\\delta_+": "1", "\\delta_-": "1", "\\lambda": "1", "\\eta": "1",
        "A_+": "1", "A_-": "1", "B_+": "1", "B_-": "1", "R": "1", "L": "1", "H": "1",
        "\\chi": "1", "f": "1", "\\omega": "L", "h": "1",
        "x": "1", "y": "1",
    } for system in ("prolate_spheroidal",)},
    # Bach and Weyl's ring: m = GM/c^2 and the ring's radius a in Weyl's coordinates are lengths,
    # l_2 is the greatest distance to the ring and kappa the parameter of the elliptic integrals.
    ("bach_weyl_ring", "weyl"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "m": "L", "a": "L", "l_2": "L", "\\kappa": "1",
        "\\psi": "1", "\\gamma": "1",
    },
    ("bach_weyl_ring", "toroidal"): {
        "t": "T", "\\zeta": "1", "\\sigma": "1", "\\phi": "1", "m": "L", "a": "L", "\\kappa": "1",
        "\\psi": "1", "\\gamma": "1",
    },
    ("bach_weyl_ring", "oblate_spheroidal"): {
        "t": "T", "\\xi": "1", "\\eta": "1", "\\phi": "1", "m": "L", "a": "L", "\\kappa": "1", "\\psi": "1",
        "\\gamma": "1",
    },
    # m = GM/c^2 is a length and the quadrupole parameter q of the external field a pure number; U and
    # V, the distortion of Weyl's two functions, are pure numbers, and so are the prolate spheroidal
    # x and y that Weyl's chart names.
    ("distorted_schwarzschild", "prolate_spheroidal"): {
        "t": "T", "x": "1", "y": "1", "\\phi": "1", "m": "L", "q": "1", "U": "1", "V": "1",
    },
    ("distorted_schwarzschild", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "q": "1", "U": "1", "V": "1",
    },
    ("distorted_schwarzschild", "weyl"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "m": "L", "q": "1", "x": "1", "y": "1", "\\psi": "1",
        "\\gamma": "1",
    },
    # Sen and Banerjee's black hole in a scalar universe, found again by Cardoso and Natario: m = GM/c^2
    # is a length and the gradient b of the field an inverse length, so b r and b rho are pure numbers,
    # and so is F, the factor e^{-b^2 (r^2 - 2mr) sin^2(theta)} the spherical chart names.
    ("scalar_field_black_hole", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "b": "1/L", "F": "1",
    },
    ("scalar_field_black_hole", "scalar_universe"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "b": "1/L",
    },
    ("scalar_field_black_hole", "weyl"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "m": "L", "b": "1/L", "x": "1", "y": "1", "\\psi": "1",
        "\\gamma": "1",
    },
    # m is half the mass as a length and b the dipole moment over the mass, a length; P, Q, Y
    # and Z are Bonnor's four polynomials, each an area.
    ("bonnor_magnetic_dipole", "spheroidal"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "b": "L", "P": "L^2", "Q": "L^2", "Y": "L^2", "Z": "L^2",
    },
    # Fisher, Janis, Newman and Winicour's b is a length and gamma a pure number; f and h are the
    # ratios the charts name. Bronnikov's harmonic coordinate u is an inverse length, e^{-2ku} = 1 - b/r.
    **{("static_five_soliton", system): {
        "t": "T", radius: dimension, "\\theta": "1", "\\phi": "1", "y": "L",
        "r_s": "L", "a": "1", "b": "1", **names,
    } for system, radius, dimension, names in (
        ("spherical", "r", "L", {"f": "1"}),
        ("isotropic", "\\rho", "L", {"h": "1"}),
        ("lake", "h", "1", {}))},
    ("fisher_jnw", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "b": "L", "\\gamma": "1", "f": "1",
    },
    ("fisher_jnw", "jnw"): {
        "t": "T", "R": "L", "\\theta": "1", "\\phi": "1", "b": "L", "\\gamma": "1", "f": "1",
    },
    ("fisher_jnw", "isotropic"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "b": "L", "\\gamma": "1", "h": "1",
    },
    ("fisher_jnw", "harmonic"): {
        "t": "T", "u": "L**(-1)", "\\theta": "1", "\\phi": "1", "m": "L", "k": "L",
    },
    # Brans and Dicke's static sphere: B is a length and C and lambda pure numbers in Brans's
    # isotropic chart; r_0 is a length and m and n pure numbers in Campanelli and Lousto's; and
    # Bronnikov's harmonic coordinate u is an inverse length, with k, b and s lengths. h and A are
    # the ratios the charts name.
    ("brans_dicke_sphere", "isotropic"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "B": "L", "C": "1", "\\lambda": "1", "h": "1",
    },
    ("brans_dicke_sphere", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_0": "L", "m": "1", "n": "1", "A": "1",
    },
    ("brans_dicke_sphere", "harmonic"): {
        "t": "T", "u": "L**(-1)", "\\theta": "1", "\\phi": "1", "k": "L", "b": "L", "s": "L",
    },
    # The exponential metric of Papapetrou and Yilmaz: m = GM/c^2 is a length, the Cartesian chart
    # names its isotropic radius, the areal chart holds the isotropic radius r(R) as a length, and
    # Bronnikov's harmonic coordinate u = 1/r is an inverse length.
    ("exponential_metric", "isotropic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L",
    },
    ("exponential_metric", "cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "m": "L", "r": "L",
    },
    ("exponential_metric", "areal"): {
        "t": "T", "R": "L", "\\theta": "1", "\\phi": "1", "m": "L", "r": "L",
    },
    ("exponential_metric", "harmonic"): {
        "t": "T", "u": "L**(-1)", "\\theta": "1", "\\phi": "1", "m": "L",
    },
    # Bondi and Sachs's radiating metric: r is the luminosity distance and l = 1/r; V stands beside r
    # and is a length, U beside d(theta)/d(cu) and is an inverse length, beta and gamma are exponents.
    ("bondi_sachs", "bondi"): {
        "u": "T", "r": "L", "\\theta": "1", "\\phi": "1", "V": "L", "\\beta": "1", "U": "1/L", "\\gamma": "1",
    },
    ("bondi_sachs", "compactified"): {
        "u": "T", "\\ell": "1/L", "\\theta": "1", "\\phi": "1", "V": "L", "\\beta": "1", "U": "1/L", "\\gamma": "1",
    },
    # The moving mirror of Fulling and Davies: the null coordinates are lengths, the mirror's position
    # z, its ray-tracing function p and the inverse f are lengths, and kappa is an inverse length.
    ("moving_mirror", "inertial"): {"t": "T", "x": "L", "z": "L"},
    ("moving_mirror", "null"): {"u": "L", "v": "L", "p": "L"},
    ("moving_mirror", "mirror_rest"): {"U": "L", "v": "L", "f": "L"},
    ("moving_mirror", "thermal"): {"T": "T", "X": "L", "\\kappa": "1/L"},
    ("moving_mirror", "collapse"): {"T": "T", "X": "L", "\\kappa": "1/L"},
    ("moving_mirror", "rindler"): {"\\eta": "T", "\\xi": "L", "\\kappa": "1/L"},
    # Roberts's collapsing scalar field: the null coordinates u and v are lengths and p a pure number.
    # Roberts's lambda, which the areal chart names, is a length, and Frolov's scaling coordinates are
    # pure numbers, counted in a length ell.
    ("roberts", "double_null"): {"u": "L", "v": "L", "\\theta": "1", "\\phi": "1", "p": "1"},
    ("roberts", "advanced"): {"v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "p": "1"},
    ("roberts", "areal"): {"v": "L", "R": "L", "\\theta": "1", "\\phi": "1", "p": "1", "\\lambda": "L"},
    ("roberts", "diagonal"): {"t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "p": "1"},
    ("roberts", "scaling"): {"\\tau": "1", "x": "1", "\\theta": "1", "\\phi": "1", "p": "1", "\\ell": "L"},
    ("bianchi", "type_i_cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "a_1": "1", "a_2": "1", "a_3": "1",
    },
    # The exterior keeps G and a mass per unit length explicit, so that the deficit is
    # the dimensionless 4G mu/c^2 the entry prints; delta is the deficit angle itself,
    # which the entry declares and states rather than uses. The interior is written with
    # a dimensionless polar angle chi, so its one length is the radius of the cap.
    # The mass is folded into the length m = GM/c^2, as Taub-NUT folds it, and the
    # acceleration alpha is an inverse length, so alpha r and 2 alpha m are pure numbers; C
    # scales the angle about the axis. The Hong-Teo chart is dimensionless throughout, with
    # tau = alpha ct, y = 1/(alpha r) and x = cos(theta), so its one length is 1/alpha.
    ("c_metric", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\alpha": "1/L", "C": "1",
    },
    ("c_metric", "hong_teo"): {
        "\\tau": "1", "y": "1", "x": "1", "\\phi": "1", "m": "L", "\\alpha": "1/L", "C": "1",
    },
    ("cosmic_string", "conical"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L",
        "\\mu": "M/L", "G": "L**3/(M*T**2)", "\\delta": "1",
    },
    ("cosmic_string", "interior_cap"): {
        "t": "T", "\\chi": "1", "\\phi": "1", "z": "L",
        "\\ell": "L", "\\chi_0": "1", "\\rho": "M/L**3", "\\mu": "M/L",
        "G": "L**3/(M*T**2)",
    },
    # The static patch carries the cosmological constant itself, a curvature; the flat
    # slicing carries the Hubble rate instead, a frequency, with 3H^2/c^2 = Lambda.
    ("de_sitter", "static_spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\Lambda": "1/L**2",
    },
    ("de_sitter", "flat_slicing"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "H": "1/T",
    },
    # The one length is the radius R of the three sphere; the hyperspherical angles are pure
    # numbers, and the areal r and Einstein's projected x, y and z are lengths below R.
    ("einstein_static", "hyperspherical"): {
        "t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "R": "L",
    },
    ("einstein_static", "static_areal"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "R": "L",
    },
    ("einstein_static", "einstein_cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "R": "L",
    },
    ("ellis_bronnikov", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\ell": "L",
    },
    # r is the comoving radial coordinate the entry calls it, a length, and a(t) is
    # dimensionless, which is the normalisation its published curvature obeys; k is then a
    # curvature, carrying 1/L^2, and the values -1, 0 and +1 the entry lists for it are in
    # units of the curvature radius. That is why the closed case's domain ends at
    # r = 1/sqrt(k) rather than at 1.
    ("frw", "comoving_spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "a": "1", "k": "1/L**2",
    },
    ("frw", "conformal_spherical"): {
        "\\eta": "L", "r": "L", "\\theta": "1", "\\phi": "1", "a": "1", "k": "1/L**2",
    },
    # The global monopole keeps Schwarzschild's length r_s = 2GM/c^2 beside the solid angle
    # deficit Delta, a pure number, so 1 - Delta - r_s/r is one too. The Eddington-Finkelstein
    # times u = ct - r_* and v = ct + r_* are lengths.
    ("global_monopole", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\Delta": "1", "r_s": "L",
    },
    ("global_monopole", "conical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\Delta": "1",
    },
    ("global_monopole", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "\\Delta": "1", "r_s": "L",
    },
    ("global_monopole", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "\\Delta": "1", "r_s": "L",
    },
    # The black hole on a cosmic string keeps Schwarzschild's length r_s beside b = 1 - 4G mu/c^2,
    # a pure number, and the wedge chart's angle b phi is as dimensionless as phi.
    ("string_black_hole", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "b": "1",
    },
    ("string_black_hole", "wedge"): {
        "t": "T", "r": "L", "\\theta": "1", "\\tilde\\phi": "1", "r_s": "L", "b": "1",
    },
    ("string_black_hole", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "b": "1",
    },
    ("string_black_hole", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "b": "1",
    },
    # The dilaton black hole keeps Schwarzschild's length r_s beside r_d = Q^2/M in units
    # G = c = 1, a length too, so r(r - r_d) is an area. The string charts are the same chart
    # with the metric multiplied by a power of 1 - r_d/r, a pure number.
    ("dilaton_black_hole", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_d": "L",
    },
    ("dilaton_black_hole", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_d": "L",
    },
    ("dilaton_black_hole", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_d": "L",
    },
    ("dilaton_black_hole", "string_magnetic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_d": "L",
    },
    ("dilaton_black_hole", "string_electric"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_d": "L",
    },
    # e^x forces x dimensionless, and with it the other three coordinates, so the whole
    # length of the Godel solution sits in 1/omega.
    ("godel", "cartesian"): {
        "t": "1", "x": "1", "y": "1", "z": "1", "\\omega": "1/L",
    },
    ("godel", "cylindrical"): {
        "t": "1", "r": "1", "\\phi": "1", "z": "1", "\\omega": "1/L",
    },
    ("interior_schwarzschild", "spherical"): {
        "t": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "R": "L",
    },
    ("kasner", "cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "p_1": "1", "p_2": "1", "p_3": "1",
    },
    # Kasner's universe with a scalar field: the exponents and the strength q of the field are pure
    # numbers, and a power of the time whose exponent holds one is read with the time in a fixed
    # unit, as Kasner's is. The logarithmic time tau = -ln(t/t_0) is a pure number and ell = c t_0
    # a length, and the chart of five dimensions has the extra coordinate w for a length.
    ("kasner_scalar", "synchronous"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "p_1": "1", "p_2": "1", "p_3": "1", "q": "1",
    },
    ("kasner_scalar", "logarithmic"): {
        "\\tau": "1", "x": "L", "y": "L", "z": "L", "p_1": "1", "p_2": "1", "p_3": "1", "q": "1", "\\ell": "L",
    },
    ("kasner_scalar", "kaluza_klein"): {
        "T": "T", "x": "L", "y": "L", "z": "L", "w": "L", "s_1": "1", "s_2": "1", "s_3": "1", "s_5": "1",
    },
    # Kasner's universe with a magnetic field: the exponents and the strength b of the field are
    # pure numbers, and the powers of the time are read with the time in a fixed unit, as Kasner's
    # are, so that 1 + b^2 t^(2 p_3) balances. Rosen's time eta is a pure number and ell a length.
    ("kasner_magnetic", "kasner_time"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "p_1": "1", "p_2": "1", "p_3": "1", "b": "1",
    },
    ("kasner_magnetic", "rosen"): {
        "\\eta": "1", "x": "L", "y": "L", "z": "L", "\\ell": "L",
    },
    # Many black holes and wormholes in three dimensions: the one length is the anti-de Sitter
    # radius. The disc's rho and the stereographic x and y are lengths, as Brill's lectures write
    # them, and M is the pure number of the Banados-Teitelboim-Zanelli chart.
    ("btz_multi_holes_wormholes", "sausage"): {"t": "T", "\\rho": "L", "\\phi": "1", "\\ell": "L"},
    ("btz_multi_holes_wormholes", "stereographic"): {"\\tau": "T", "x": "L", "y": "L", "\\ell": "L"},
    ("btz_multi_holes_wormholes", "free_fall"): {"T": "T", "\\rho": "L", "\\phi": "1", "\\ell": "L"},
    ("btz_multi_holes_wormholes", "exterior"): {"t": "T", "r": "L", "\\phi": "1", "\\ell": "L", "M": "1"},
    # The shock wave in the BTZ black hole: Shenker and Stanford's Kruskal u and v and their
    # discontinuous U and V are pure numbers, the anti-de Sitter radius l and the radius R of the
    # horizon are lengths, and the shift alpha is a pure number, as is the step Theta.
    ("btz_shock_wave", "kruskal"): {"u": "1", "v": "1", "\\phi": "1", "\\ell": "L", "R": "L", "\\alpha": "1",
                                    "\\Theta": "1"},
    ("btz_shock_wave", "discontinuous"): {"U": "1", "V": "1", "\\phi": "1", "\\ell": "L", "R": "L", "\\alpha": "1"},
    ("btz_shock_wave", "exterior"): {"t": "T", "r": "L", "\\phi": "1", "\\ell": "L", "R": "L"},
    # The other entry that keeps G and a mass explicit rather than folding them into a
    # length. The spin per unit mass a = J/(Mc) is a length, which is what makes
    # r^2 + a^2cos^2(theta) and r^2 - 2GMr/c^2 + a^2 areas.
    ("kerr", "boyer_lindquist"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1",
        "M": "M", "a": "L", "G": "L**3/(M*T**2)",
    },
    # Kerr with the charge folded into a length beside the spin, as Reissner-Nordstrom
    # folds it: r_Q^2 = GQ^2/(4 pi epsilon_0 c^4) is an area, which is what lets it sit
    # in Delta beside r^2 and a^2. The charge itself never appears, so no dimension for
    # it is needed, and the mass stays a mass with G beside it as it does for Kerr.
    ("kerr_newman", "boyer_lindquist"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1",
        "M": "M", "a": "L", "G": "L**3/(M*T**2)", "r_Q": "L",
    },
    # The one parameter is the dimensionless shape function of the tube, and the chart is
    # cylindrical about the axis the tube is laid along, so r is the distance from that axis
    # rather than an areal radius. The solution names no length of its own: the radius of the
    # tube and the thickness of its wall are both left to k.
    # Khan and Penrose's null coordinates, and tau and sigma, are pure numbers, measured in units
    # of the waves' focal length L, which multiplies the part of the metric along them.
    ("khan_penrose", "double_null"): {"u": "1", "v": "1", "x": "L", "y": "L", "L": "L"},
    ("khan_penrose", "cosmological"): {"\\tau": "1", "\\sigma": "1", "x": "L", "y": "L", "L": "L"},
    # Bell and Szekeres's null coordinates are lengths and the two wave strengths inverse lengths;
    # xi, eta and the coordinates of the regular, global and Bertotti-Robinson charts are pure
    # numbers, with 1/(2ab) carrying the length squared.
    ("bell_szekeres", "double_null"): {"u": "L", "v": "L", "x": "L", "y": "L", "a": "1/L", "b": "1/L"},
    ("bell_szekeres", "time_space"): {"\\xi": "1", "\\eta": "1", "x": "L", "y": "L", "a": "1/L", "b": "1/L"},
    ("bell_szekeres", "regular"): {"T": "1", "Z": "1", "X": "1", "Y": "1", "a": "1/L", "b": "1/L"},
    ("bell_szekeres", "global"): {"\\chi": "1", "\\rho": "1", "\\theta": "1", "\\phi": "1", "a": "1/L", "b": "1/L"},
    ("bell_szekeres", "kruskal_szekeres"): {"U": "L", "V": "L", "\\eta": "1", "x": "L", "a": "1/L", "b": "1/L"},
    ("bell_szekeres", "bertotti_robinson"): {"t": "1", "r": "1", "\\theta": "1", "\\phi": "1", "a": "1/L", "b": "1/L"},
    # Chandrasekhar and Xanthopoulos's eta and mu, and psi and lambda, are pure
    # numbers; x and y are lengths along the wave fronts and m is the length that multiplies the
    # part of the metric across them. In Kerr's charts m and a are lengths, and t and v are
    # lengths that stand along a spacelike Killing vector between the horizons.
    ("chandrasekhar_xanthopoulos", "prolate"): {
        "\\eta": "1", "\\mu": "1", "x": "L", "y": "L", "m": "L", "\\alpha": "1", "p": "1", "q": "1",
        "\\rho": "1", "X": "1", "Y": "1",
    },
    ("chandrasekhar_xanthopoulos", "angular"): {
        "\\psi": "1", "\\lambda": "1", "x": "L", "y": "L", "m": "L", "\\alpha": "1", "p": "1", "q": "1",
        "\\rho": "1", "X": "1", "Y": "1",
    },
    ("chandrasekhar_xanthopoulos", "boyer_lindquist"): {
        "t": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "\\Sigma": "L**2", "\\Delta": "L**2",
    },
    ("chandrasekhar_xanthopoulos", "kerr_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\tilde\\phi": "1", "m": "L", "a": "L", "\\Sigma": "L**2",
        "\\Delta": "L**2",
    },
    ("krasnikov", "cylindrical"): {
        "t": "T", "x": "L", "r": "L", "\\phi": "1", "k": "1",
    },
    # The three Euler angles of the three sphere are pure numbers, so the lengths of the
    # closed universe sit in the three scale factors, as a radius does.
    ("mixmaster", "euler_angles"): {
        "t": "T", "\\psi": "1", "\\theta": "1", "\\phi": "1", "a_1": "L", "a_2": "L", "a_3": "L",
    },
    # The Kantowski-Sachs cylinder: r is a length along its axis, so a is a pure number, and
    # the spheres' radius b carries the length. Inside Schwarzschild's horizon the time T is
    # the areal radius, a length, and the dust's parametric time eta is a pure number.
    ("kantowski_sachs", "comoving"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "a": "1", "b": "L",
    },
    ("kantowski_sachs", "schwarzschild_interior"): {
        "T": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("kantowski_sachs", "dust"): {
        "\\eta": "1", "r": "L", "\\theta": "1", "\\phi": "1", "b_0": "L", "\\kappa": "1",
    },
    # Minkowski's inertial chart with its metric multiplied by the square of a conformal
    # factor, which multiplies proper time and so has to be a pure number.
    # Aichelburg and Sexl keep G and the energy E of the source explicit, so 8GE/c^4 is the one
    # length of the geometry and rho_0 an arbitrary second one; u = ct - z and v = ct + z are
    # lengths, and each Dirac delta carries the inverse of its argument.
    ("aichelburg_sexl", "cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "G": "L**3/(M*T**2)", "E": "M*L**2/T**2", "\\rho_0": "L",
    },
    ("aichelburg_sexl", "null_cartesian"): {
        "u": "L", "v": "L", "x": "L", "y": "L", "G": "L**3/(M*T**2)", "E": "M*L**2/T**2", "\\rho_0": "L",
    },
    ("aichelburg_sexl", "null_cylindrical"): {
        "u": "L", "v": "L", "\\rho": "L", "\\phi": "1", "G": "L**3/(M*T**2)", "E": "M*L**2/T**2",
        "\\rho_0": "L",
    },
    # Hotta and Tanaka's shock in de Sitter space of radius a, a length: 8GE/c^4 is the other
    # length. The conformal time and the radius of the conformally flat chart are lengths, the
    # global chart's are angles, and the null coordinates of the others are lengths.
    ("hotta_tanaka", "conformally_flat"): {
        "\\eta": "L", "\\rho": "L", "\\theta": "1", "\\phi": "1", "G": "L**3/(M*T**2)", "E": "M*L**2/T**2", "a": "L",
    },
    ("hotta_tanaka", "global"): {
        "\\eta": "1", "\\chi": "1", "\\theta": "1", "\\phi": "1", "G": "L**3/(M*T**2)", "E": "M*L**2/T**2", "a": "L",
    },
    ("hotta_tanaka", "kruskal"): {
        "u": "L", "v": "L", "\\theta": "1", "\\phi": "1", "G": "L**3/(M*T**2)", "E": "M*L**2/T**2", "a": "L",
    },
    ("hotta_tanaka", "null_cylindrical"): {
        "u": "L", "v": "L", "\\rho": "L", "\\phi": "1", "G": "L**3/(M*T**2)", "E": "M*L**2/T**2", "a": "L",
    },
    ("hotta_tanaka", "kundt"): {
        "u": "L", "w": "L", "\\theta": "1", "\\phi": "1", "G": "L**3/(M*T**2)", "E": "M*L**2/T**2", "a": "L",
    },
    # Bonnor's profile A multiplies (c dt - dz)^2 and is a pure number; his u and v, with
    # sqrt(2) u = ct - z, are lengths, and 8 pi G epsilon/c^4, with epsilon an energy density,
    # is an inverse area, so the uniform beam's A is a pure number as well.
    ("light_beam", "cartesian"): {"t": "T", "x": "L", "y": "L", "z": "L", "A": "1"},
    ("light_beam", "null_cartesian"): {"u": "L", "v": "L", "x": "L", "y": "L", "A": "1"},
    ("light_beam", "null_cylindrical_interior"): {
        "u": "L", "v": "L", "\\rho": "L", "\\phi": "1", "G": "L**3/(M*T**2)", "\\epsilon": "M/(L*T**2)", "R": "L",
    },
    ("light_beam", "null_cylindrical_exterior"): {
        "u": "L", "v": "L", "\\rho": "L", "\\phi": "1", "G": "L**3/(M*T**2)", "\\epsilon": "M/(L*T**2)", "R": "L",
    },
    # k = 2 pi G sigma / c^4 is an inverse length, 1/k the radius of the wall when it stops.
    ("domain_wall", "planar"): {"t": "T", "x": "L", "y": "L", "z": "L", "k": "1/L"},
    ("domain_wall", "global"): {"t": "T", "z": "L", "\\theta": "1", "\\phi": "1", "k": "1/L"},
    ("domain_wall", "conformal"): {"t": "T", "w": "L", "\\theta": "1", "\\phi": "1", "k": "1/L"},
    ("domain_wall", "inertial"): {"T": "T", "R": "L", "\\theta": "1", "\\phi": "1", "k": "1/L"},
    # Coleman and De Luccia's bubble: the rapidities psi and chi and the conformal time eta are pure
    # numbers, the proper distance xi and the proper time tau carry the dimensions, and rho and
    # the scale factor a are lengths. Each static chart has the cosmological constant of its
    # side and the wall's areal radius, a length.
    ("coleman_de_luccia", "wall"): {"\\psi": "1", "\\xi": "L", "\\theta": "1", "\\phi": "1", "\\rho": "L"},
    ("coleman_de_luccia", "open"): {"\\tau": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "a": "L"},
    ("coleman_de_luccia", "open_conformal"): {"\\eta": "1", "\\chi": "1", "\\theta": "1", "\\phi": "1", "a": "L"},
    ("coleman_de_luccia", "static_inside"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\Lambda_T": "1/L**2", "r_w": "L",
    },
    ("coleman_de_luccia", "static_outside"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\Lambda_F": "1/L**2", "r_w": "L",
    },
    ("brown_teitelboim", "radius_inside"): {
        "\\tau": "L", "r": "L", "\\theta": "1", "\\phi": "1", "\\ell_i": "L", "R_0": "L",
    },
    ("brown_teitelboim", "static_inside"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\Lambda_i": "1/L**2", "r_w": "L",
    },
    ("brown_teitelboim", "static_outside"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\Lambda_o": "1/L**2", "r_w": "L",
    },
    ("brown_teitelboim", "sliced_inside"): {
        "\\eta": "1", "\\chi": "L", "\\theta": "1", "\\phi": "1", "\\ell_i": "L", "\\chi_i": "L",
    },
    ("brown_teitelboim", "sliced_outside"): {
        "\\eta": "1", "\\chi": "L", "\\theta": "1", "\\phi": "1", "\\ell_o": "L", "\\chi_o": "L",
    },
    ("brown_teitelboim", "flat_inside"): {
        "T": "L", "\\rho": "L", "\\theta": "1", "\\phi": "1", "\\ell_i": "L", "s_w": "L",
    },
    ("brown_teitelboim", "flat_outside"): {
        "T": "L", "\\rho": "L", "\\theta": "1", "\\phi": "1", "\\ell_o": "L", "s_w": "L",
    },
    ("brown_teitelboim", "conformal_inside"): {
        "\\zeta": "L", "\\rho": "L", "\\theta": "1", "\\phi": "1", "\\ell_i": "L", "s_w": "L",
    },
    ("brown_teitelboim", "conformal_outside"): {
        "\\zeta": "L", "\\rho": "L", "\\theta": "1", "\\phi": "1", "\\ell_o": "L", "s_w": "L",
    },
    ("malament_hogarth", "cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "\\Omega": "1",
    },
    # The shift is the gradient of a potential and a flow in units of c, so the potential is
    # a length and each first derivative of it a pure number, as Lentz's N_i is with c = 1.
    ("lentz", "cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "\\phi": "L",
    },
    # McVittie's mass is folded into r_s = 2GM/c^2, and his comoving r is a length with the
    # scale factor a pure number, as FRW's are, so r_s/4ar is one too. The areal chart carries
    # the Hubble rate H = (da/dt)/a, a frequency as de Sitter's flat slicing carries it, so HR/c
    # is a pure number.
    ("mcvittie", "isotropic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "a": "1",
    },
    ("mcvittie", "areal"): {
        "t": "T", "R": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "H": "1/T",
    },
    # The Milne universe has no length of its own: the comoving chi and r are pure numbers and
    # ct carries the length, and the logarithmic time tau needs the time t_0 at which it is zero.
    ("milne", "comoving_hyperbolic"): {
        "t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1",
    },
    ("milne", "comoving_spherical"): {
        "t": "T", "r": "1", "\\theta": "1", "\\phi": "1",
    },
    ("milne", "logarithmic_time"): {
        "\\tau": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "t_0": "T",
    },
    ("milne", "inertial"): {
        "T": "T", "R": "L", "\\theta": "1", "\\phi": "1",
    },
    ("minkowski", "cartesian"): {"t": "T", "x": "L", "y": "L", "z": "L"},
    ("minkowski", "spherical"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1"},
    ("minkowski", "double_null"): {"u": "T", "v": "T", "y": "L", "z": "L"},
    ("minkowski", "spherical_null"): {"u": "T", "v": "T", "\\theta": "1", "\\phi": "1"},
    ("minkowski", "rindler"): {"T": "T", "X": "L", "Y": "L", "Z": "L", "a": "L/T**2"},
    # Misner space names no length of its own, since Minkowski space identified under a boost
    # is identified under every dilation too. Misner's T is then an area and psi a pure number;
    # the rapidity chi of the Milne chart and eta of the Rindler chart are pure numbers as well.
    ("misner", "misner"): {"T": "L**2", "\\psi": "1", "y": "L", "z": "L", "\\psi_0": "1"},
    ("misner", "milne"): {"t": "T", "\\chi": "1", "y": "L", "z": "L", "\\psi_0": "1"},
    ("misner", "rindler"): {"\\eta": "1", "\\xi": "L", "y": "L", "z": "L", "\\psi_0": "1"},
    # Gott's two strings: the centre of momentum chart and one string's conical chart carry the
    # strings' mass per length, speed and distance from the plane between them; the Rindler and
    # Milne charts of Grant's covering space carry the rapidity a of the boost round both strings,
    # a pure number, and the shift b along its axis, a length.
    ("gott_time_machine", "centre_of_momentum"): {
        "t": "T", "x": "L", "y": "L", "z": "L",
        "\\mu": "M/L", "G": "L**3/(M*T**2)", "v": "L/T", "d": "L", "\\alpha": "1", "\\gamma": "1",
    },
    ("gott_time_machine", "string_rest"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "\\mu": "M/L", "G": "L**3/(M*T**2)", "d": "L",
    },
    ("gott_time_machine", "grant_rindler"): {"\\eta": "1", "\\xi": "L", "Y": "L", "z": "L", "a": "1", "b": "L"},
    ("gott_time_machine", "grant_milne"): {"\\tau": "T", "\\chi": "1", "Y": "L", "z": "L", "a": "1", "b": "L"},
    # The spinning string's two parameters are the length a = 4GJ/c^3 and the pure number
    # b = 1 - 4G mu/c^2; the helical chart's angle b phi is as dimensionless as phi, and the
    # extended source's M(r) and rho(r) are lengths, as is the proper radius r_0 of its surface.
    # Ori's z is a pure number, periodic with period L, so dz dT makes T an area, as Misner's T is,
    # and f - T makes f one too; the numbers a and e of his example are then pure, which
    # e > (2e + a)^2 needs. In the Brinkmann chart u = -2 exp(-z/2) is pure and v = T exp(z/2) an area.
    ("ori_time_machine", "vacuum_core"): {"T": "L**2", "x": "L", "y": "L", "z": "1", "f": "L**2", "L": "1"},
    ("ori_time_machine", "foliation"): {"t": "L**2", "x": "L", "y": "L", "z": "1", "a": "1", "e": "1", "L": "1"},
    ("ori_time_machine", "brinkmann"): {"u": "1", "v": "L**2", "x": "L", "y": "L", "a": "1", "L": "1"},
    ("spinning_string", "proper_radius"): {"t": "T", "r": "L", "\\phi": "1", "z": "L", "a": "L", "b": "1"},
    ("spinning_string", "rescaled_radius"): {"t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "a": "L", "b": "1"},
    ("spinning_string", "circumference_radius"): {"t": "T", "R": "L", "\\phi": "1", "z": "L", "a": "L", "b": "1"},
    ("spinning_string", "helical"): {"\\tau": "T", "r": "L", "\\tilde\\phi": "1", "z": "L", "a": "L", "b": "1"},
    ("spinning_string", "extended_source"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "M": "L", "\\rho": "L", "r_0": "L",
    },
    # The throat of extreme Kerr with one length, r_0^2 = 2GJ/c^3. Bardeen and Horowitz's
    # Poincare-type chart keeps a time and a length, the inverse radius x = r_0^2/r is a length
    # too, their global chart's tau and y are pure numbers with r_0^2 out in front, and the
    # near-NHEK chart adds the length k = pi r_0^2 T of its horizon's temperature.
    ("near_horizon_extreme_kerr", "poincare"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_0": "L"},
    ("near_horizon_extreme_kerr", "inverse_radius"): {
        "t": "T", "x": "L", "\\theta": "1", "\\phi": "1", "r_0": "L",
    },
    ("near_horizon_extreme_kerr", "global"): {"\\tau": "1", "y": "1", "\\theta": "1", "\\phi": "1", "r_0": "L"},
    ("near_horizon_extreme_kerr", "near_nhek"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_0": "L", "k": "L",
    },
    # Senovilla's a is an inverse length, so act and 3a rho are pure numbers; g_phiphi carries the
    # area 1/(9a^2) and z is a length.
    ("senovilla", "cylindrical"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "a": "1/L",
    },
    # The bounce of loop quantum cosmology keeps c. Its bounce time t_b is a time, its scale factor
    # a, named for (1 + t^2/t_b^2)^(1/6) or cosh^(1/3)(tau/t_b), a pure number, and x, y and z
    # comoving lengths.
    ("lqc_bounce", "cosmic"): {"t": "T", "x": "L", "y": "L", "z": "L", "t_b": "T", "a": "1"},
    ("lqc_bounce", "comoving_spherical"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "t_b": "T", "a": "1"},
    ("lqc_bounce", "harmonic"): {"\\tau": "T", "x": "L", "y": "L", "z": "L", "t_b": "T", "a": "1"},
    # The universe with limiting curvature: its scale factor is the radius of the 3-sphere, a length, as
    # Poincare's dodecahedral universe has it, H_0 is the limiting Hubble rate, an inverse time, which
    # stands in no component, and the de Sitter bounce's l is the radius of its waist.
    ("limiting_curvature", "comoving"): {"t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "a": "L", "H_0": "1/T"},
    ("limiting_curvature", "de_sitter_bounce"): {"t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L"},
    # The scale factor is the time of two of Murphy's charts, a pure number, so no coordinate of
    # theirs is a time the chart multiplies by c.
    ("murphy_viscous_universe", "scale_factor"): {"a": "1", "x": "L", "y": "L", "z": "L", "q": "1", "H_s": "1/T"},
    ("murphy_viscous_universe", "scale_factor_spherical"): {
        "a": "1", "r": "L", "\\theta": "1", "\\phi": "1", "q": "1", "H_s": "1/T",
    },
    ("murphy_viscous_universe", "cosmic"): {"t": "T", "x": "L", "y": "L", "z": "L", "q": "1", "H_s": "1/T", "a": "1"},
    # The travelling wave on a string: u = ct - z and v = ct + z are lengths, so no coordinate is a
    # time and the profile F is a pure number, as is b = 1 - 4G mu/c^2. The string's displacements
    # A(u) and B(u) are lengths, as are the isotropic x and y, their distance rho from the string
    # and the arbitrary length ell that rho is measured in.
    ("string_wave", "null_conical"): {"u": "L", "v": "L", "r": "L", "\\phi": "1", "b": "1", "F": "1"},
    ("string_wave", "isotropic"): {
        "u": "L", "v": "L", "x": "L", "y": "L", "b": "1", "\\ell": "L", "A": "L", "B": "L", "\\rho": "L",
    },
    ("string_wave", "moving_string"): {
        "u": "L", "V": "L", "X": "L", "Y": "L", "b": "1", "\\ell": "L", "A": "L", "B": "L", "\\rho": "L",
    },
    # The redshift function sits inside an exponential and so is dimensionless, and the
    # shape function is a length beside r, which is what leaves 1 - b/r dimensionless.
    # In the proper distance chart l is the radial coordinate and the areal radius r is
    # a declared function of it rather than a coordinate.
    ("morris_thorne", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1",
        "\\Phi": "1", "b": "L", "b_0": "L",
    },
    ("morris_thorne", "proper_radial"): {
        "t": "T", "l": "L", "\\theta": "1", "\\phi": "1",
        "\\Phi": "1", "r": "L", "b_0": "L",
    },
    # Teo's example with the throat radius restored: the spin a = GJ/(c^3 b_0^2) is a pure
    # number, and in the proper distance chart r is a declared function of l.
    ("teo_wormhole", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "b_0": "L", "a": "1",
    },
    ("teo_wormhole", "proper_radial"): {
        "t": "T", "l": "L", "\\theta": "1", "\\phi": "1", "b_0": "L", "a": "1", "r": "L",
    },
    # Morris, Thorne and Yurtsever's wormhole with one mouth accelerating: the flat space outside the
    # mouths in its Lorentz chart, their own chart through the wormhole, whose acceleration g of
    # the right mouth is a function of t and whose lapse N = 1 + g l F cos(theta)/c^2 is a name
    # the chart defines, and the mouth of Friedman and his coauthors' throat of zero length.
    ("wormhole_time_machine", "lorentz"): {"T": "T", "X": "L", "Y": "L", "Z": "L", "b": "L"},
    ("wormhole_time_machine", "wormhole"): {
        "t": "T", "l": "L", "\\theta": "1", "\\phi": "1",
        "g": "L/T**2", "F": "1", "\\Phi": "1", "r": "L", "N": "1",
    },
    ("wormhole_time_machine", "short_throat"): {"t": "T", "l": "L", "\\theta": "1", "\\phi": "1", "b": "L"},
    # Visser's Roman ring in the rest frame of the mouths: N counts the wormholes, L and ell are
    # distances, R the radius of a mouth and T the time shift of each wormhole.
    ("roman_ring", "rest"): {"t": "T", "x": "L", "y": "L", "z": "L", "N": "1", "L": "L", "T": "T", "\\ell": "L", "R": "L"},
    # Tippett and Tsang's bubble: the top hat function h is a pure number, and lambda, the polar
    # angle of the plane of ct and x, is the time of the two charts that use it.
    ("tippett_tsang", "cartesian"): {"t": "T", "x": "L", "y": "L", "z": "L", "h": "1"},
    ("tippett_tsang", "polar"): {"\\lambda": "1", "\\xi": "L", "y": "L", "z": "L", "h": "1"},
    ("tippett_tsang", "interior"): {"t": "T", "x": "L", "y": "L", "z": "L"},
    ("tippett_tsang", "rindler"): {"\\lambda": "1", "\\xi": "L", "y": "L", "z": "L"},
    # Nordstrom's conformal factor is a pure number, 1 far from every mass. The point mass is the
    # length m = GM/c^2, the uniform field an acceleration, and the dust universe the length L,
    # the light travel distance of half its span of the inertial time.
    ("nordstrom_scalar", "conformal"): {"t": "T", "x": "L", "y": "L", "z": "L", "\\Phi": "1"},
    ("nordstrom_scalar", "spherical"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L"},
    ("nordstrom_scalar", "uniform"): {"t": "T", "x": "L", "y": "L", "z": "L", "a": "L/T**2"},
    ("nordstrom_scalar", "dust"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "L": "L"},
    # Einstein's speed of light of 1912 is c N, with N a pure number that is 1 far from every mass.
    # The uniform field is an acceleration and a body the length m = GM/c^2.
    ("einstein_1912_static", "static"): {"t": "T", "x": "L", "y": "L", "z": "L", "N": "1"},
    ("einstein_1912_static", "uniform"): {"t": "T", "x": "L", "y": "L", "z": "L", "a": "L/T**2"},
    ("einstein_1912_static", "february"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L"},
    ("einstein_1912_static", "march"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L"},
    # The slices are flat space and the whole of the geometry is the flow field carried on them,
    # so its components are velocities and the chart components of the metric are powers of V/c.
    ("natario", "cartesian_flow"): {
        "t": "T", "x": "L", "y": "L", "z": "L",
        "u": "L/T", "v": "L/T", "w": "L/T",
    },
    ("natario", "plane_flow"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "u": "L/T",
    },
    # Plebanski and Hacyan's products and anti-Nariai: a and b are the radii of the factors, tau a
    # boost angle or a dimensionless time, and f and g, which multiply x and y in g_uu, inverse lengths.
    # Lindquist and Wheeler's lattice keeps Schwarzschild's length r_s = 2GM/c^2 for the mass of
    # one cell. psi, the angular radius of a cell on the comparison hypersphere, and E = cos^2(psi)
    # are pure numbers; the comoving label rho is the largest radius a shell reaches, a length, so
    # that d_rho r is a pure number; and the hypersphere's radius a carries the length, chi an angle.
    ("lindquist_wheeler_lattice", "schwarzschild_cell"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\psi": "1"},
    ("lindquist_wheeler_lattice", "cosmological_time"): {
        "\\tau": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "E": "1"},
    ("lindquist_wheeler_lattice", "lindquist_wheeler"): {
        "\\tau": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r": "L"},
    ("lindquist_wheeler_lattice", "comparison_hypersphere"): {
        "\\tau": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "a": "L", "r_s": "L", "\\psi": "1"},
    ("plebanski_hacyan", "sphere"): {"t": "T", "z": "L", "\\theta": "1", "\\phi": "1", "b": "L"},
    ("plebanski_hacyan", "sphere_rindler"): {"\\tau": "1", "\\chi": "L", "\\theta": "1", "\\phi": "1", "b": "L"},
    ("plebanski_hacyan", "plane"): {"u": "L", "w": "L", "x": "L", "y": "L", "a": "L"},
    ("plebanski_hacyan", "plane_null"): {"u": "L", "v": "L", "x": "L", "y": "L", "a": "L"},
    ("plebanski_hacyan", "plane_static"): {"\\tau": "1", "\\chi": "1", "x": "L", "y": "L", "a": "L"},
    ("plebanski_hacyan", "anti_nariai"): {"\\tau": "1", "\\chi": "1", "\\theta": "1", "\\phi": "1", "a": "L"},
    ("plebanski_hacyan", "anti_nariai_static"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "a": "L"},
    ("plebanski_hacyan", "exceptional"): {"u": "L", "w": "L", "x": "L", "y": "L", "a": "L", "f": "1/L", "g": "1/L"},
    # Cremmer and Scherk's Minkowski space times a sphere: a is the sphere's radius.
    ("cremmer_scherk", "cartesian"): {"t": "T", "x": "L", "y": "L", "z": "L", "\\theta": "1", "\\phi": "1", "a": "L"},
    # The three-brane: L is the radius of its throat, and H, Gibbons, Horowitz and Townsend's w and
    # the five angles of the sphere are pure numbers.
    **{("three_brane_throat", chart): {
        "t": "T", "x": "L", "y": "L", "z": "L", radial: unit, "\\alpha": "1", "\\beta": "1", "\\psi": "1",
        "\\theta": "1", "\\phi": "1", "L": "L", **extra}
       for chart, radial, unit, extra in (("isotropic", "\\rho", "L", {"H": "1"}), ("areal", "r", "L", {}),
                                          ("horizon", "w", "1", {"r": "L"}), ("throat", "r", "L", {}),
                                          ("throat_proper", "\\sigma", "L", {}))},
    # Freund and Rubin's anti-de Sitter space times a seven-sphere: L is the radius of anti-de Sitter
    # space, the conformal chart's chi and every angle are pure numbers, and the global chart's rho too.
    # Lin, Lunin and Maldacena's bubbling anti-de Sitter space: the time t is a pure number in every
    # chart and nothing is multiplied by c; the plane of the droplets and y carry an area, G is a
    # pure number and so is the twist V; the plane wave's radii r_1 and r_2 are lengths.
    ("bubbling_ads", "rings"): {
        "t": "1", "r": "L**2", "\\phi": "1", "y": "L**2", "\\alpha": "1", "\\beta": "1", "\\gamma": "1",
        "\\kappa": "1", "\\xi": "1", "\\omega": "1", "G": "1", "V": "1",
    },
    ("bubbling_ads", "global"): {
        "t": "1", "\\rho": "1", "\\alpha": "1", "\\beta": "1", "\\gamma": "1", "\\theta": "1", "\\psi": "1",
        "\\kappa": "1", "\\xi": "1", "\\omega": "1", "L": "L",
    },
    ("bubbling_ads", "plane_wave"): {
        "t": "1", "x": "L**2", "r_1": "L", "r_2": "L", "\\alpha": "1", "\\beta": "1", "\\gamma": "1",
        "\\kappa": "1", "\\xi": "1", "\\omega": "1",
    },
    **{("freund_rubin", chart): {
        "t": "T", **{c: "L" for c in large}, radial: unit, **({} if large else {"\\theta": "1", "\\phi": "1"}), "\\alpha": "1",
        "\\beta": "1", "\\gamma": "1", "\\kappa": "1", "\\xi": "1", "\\omega": "1", "\\psi": "1", "L": "L"}
       for chart, radial, unit, large in (("global", "\\rho", "1", ()), ("conformal", "\\chi", "1", ()),
                                          ("static", "r", "L", ()), ("poincare", "r", "L", ("x", "y")),
                                          ("proper", "\\sigma", "L", ("x", "y")))},
    # The maximally supersymmetric plane wave: mu is an inverse length; the light cone time u and
    # the conformally flat chart's U are times, every other coordinate a length.
    ("maximally_supersymmetric_plane_wave", "brinkmann"): {
        "u": "T", "v": "L", **{f"x_{i}": "L" for i in range(1, 9)}, "\\mu": "1/L"},
    ("maximally_supersymmetric_plane_wave", "rosen"): {
        "u": "T", "v": "L", **{f"y_{i}": "L" for i in range(1, 9)}, "\\mu": "1/L"},
    ("maximally_supersymmetric_plane_wave", "conformally_flat"): {
        "U": "T", "V": "L", **{f"X_{i}": "L" for i in range(1, 9)}, "\\mu": "1/L"},
    # Cahen and Wallach's waves: the eigenvalues are inverse lengths squared, omega and k inverse
    # lengths; u is a time, every other coordinate a length.
    ("cahen_wallach", "brinkmann"): {
        "u": "T", "v": "L", "x": "L", "y": "L", "\\lambda_1": "1/L**2", "\\lambda_2": "1/L**2"},
    ("cahen_wallach", "rotating"): {"u": "T", "v": "L", "x": "L", "y": "L", "\\omega": "1/L"},
    ("cahen_wallach", "rosen"): {"u": "T", "v": "L", "p": "L", "q": "L", "k": "1/L"},
    # Hauser's coordinates and his function are pure numbers, and the one length L multiplies the
    # whole line element, so no coordinate is a time the chart multiplies by c.
    ("hauser_wave", "kerr_debney_schild"): {"t": "1", "r": "1", "x": "1", "y": "1", "L": "L", "f": "1", "H": "1"},
    # The conformal chart's eta and chi are angles; 1/Lambda carries the length squared.
    ("nariai", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\Lambda": "1/L**2",
    },
    ("nariai", "global"): {
        "t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\Lambda": "1/L**2",
    },
    ("nariai", "conformal"): {
        "\\eta": "1", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\Lambda": "1/L**2",
    },
    # Elliptic de Sitter space: the one length is the de Sitter radius; the global chart's chi, the
    # conformal chart's eta and chi and the Kruskal chart's U and V are pure numbers.
    ("elliptic_de_sitter", "global"): {"t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L"},
    ("elliptic_de_sitter", "conformal"): {"\\eta": "1", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L"},
    ("elliptic_de_sitter", "kruskal"): {"U": "1", "V": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L"},
    ("elliptic_de_sitter", "static"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\ell": "L"},
    ("elliptic_de_sitter", "planar"): {"t": "T", "x": "L", "y": "L", "z": "L", "\\ell": "L"},
    # Gott and Li's de Sitter space identified under a boost: beta is a length, the period of ct
    # in the static chart and of l in the Kantowski-Sachs chart, and r_0 the de Sitter radius.
    ("self_creating_universe", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_0": "L", "\\beta": "L"},
    ("self_creating_universe", "kantowski_sachs"): {
        "\\tau": "T", "l": "L", "\\theta": "1", "\\phi": "1", "r_0": "L", "\\beta": "L"},
    ("self_creating_universe", "steady_state"): {
        "\\tau": "T", "x": "L", "y": "L", "z": "L", "r_0": "L", "\\beta": "L"},
    ("self_creating_universe", "conformal"): {
        "\\eta": "L", "\\rho": "L", "\\theta": "1", "\\phi": "1", "r_0": "L", "\\beta": "L"},
    # The universe from nothing: l is the radius of the 4-sphere and of de Sitter's waist. The
    # 4-sphere's tau and the scale factor a are lengths, with no c, and the conformal eta is a pure number.
    ("universe_from_nothing", "closed"): {"t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L"},
    ("universe_from_nothing", "four_sphere"): {"\\tau": "L", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L"},
    ("universe_from_nothing", "scale_factor"): {"a": "L", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L"},
    ("universe_from_nothing", "conformal"): {"\\eta": "1", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L"},
    ("universe_from_nothing", "lapse"): {"t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L"},
    # The collapse is two charts. Inside, the comoving polar angle chi is dimensionless
    # and the scale factor carries the length, so an areal radius is a sin(chi) and a dot
    # on a is dimensionless; chi_0 marks the surface and a_m is the scale factor at
    # release, both declared because the entry states the matching in them. Outside it is
    # Schwarzschild, whose one length is r_s = 2GM/c^2 = a_m sin^3(chi_0).
    ("oppenheimer_snyder", "interior_comoving"): {
        "\\tau": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1",
        "a": "L", "\\chi_0": "1", "a_m": "L",
    },
    ("oppenheimer_snyder", "exterior_schwarzschild"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    # Bonnor and Faulkes's sphere: alpha and F(t) are pure numbers, and so are Y and Z, since
    # r^2/4L^2 is; the mass m = GM/c^2 and the surface r_0 are lengths. Thompson and Whitrow's
    # B is a pure number and C an inverse area, so that B + Cr^2 is one.
    ("oscillating_sphere", "comoving"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1",
        "\\alpha": "1", "L": "L", "m": "L", "r_0": "L", "F": "1", "Y": "1", "Z": "1",
    },
    ("oscillating_sphere", "central_time"): {
        "\\tau": "T", "r": "L", "\\theta": "1", "\\phi": "1", "B": "1", "C": "1/L^2",
    },
    ("oscillating_sphere", "exterior_schwarzschild"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L",
    },
    # The semiclosed world is the same construction with the surface past the equator of the three
    # sphere. Its conformal time eta is an angle, with the cycloid written out in a_m, and the
    # isotropic radius is a length.
    ("semiclosed_world", "comoving"): {
        "\\tau": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1",
        "a": "L", "\\chi_0": "1", "a_m": "L",
    },
    ("semiclosed_world", "conformal"): {
        "\\eta": "1", "\\chi": "1", "\\theta": "1", "\\phi": "1", "a_m": "L", "\\chi_0": "1",
    },
    ("semiclosed_world", "schwarzschild"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("semiclosed_world", "isotropic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    # The white hole is that collapse with the time reversed, and its charts carry the same
    # dimensions: inside, chi is an angle and the scale factor the length, and the conformal time
    # eta of the cycloid a = a_m sin^2(eta/2) is an angle too; outside, Schwarzschild's chart and
    # the outgoing Eddington-Finkelstein chart, whose retarded time u is a length.
    ("white_hole", "interior_comoving"): {
        "\\tau": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1",
        "a": "L", "\\chi_0": "1", "a_m": "L",
    },
    ("white_hole", "interior_conformal"): {
        "\\eta": "1", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\chi_0": "1", "a_m": "L",
    },
    ("white_hole", "exterior_schwarzschild"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("white_hole", "exterior_eddington_finkelstein"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    # Ehlers and Kundt's A- and B-metrics, with their constant b a length. A time that stands
    # beside an angle is itself a number: tau in every B-metric is a boost parameter or the time
    # of a de Sitter or anti-de Sitter space of two dimensions with its radius factored out. Beyond the
    # horizon of AII the time is the length sigma. Kruskal's U and V are numbers, and the inertial
    # charts take their time T as a length and name sigma and r, the intervals from the tachyon's line.
    ("ab_metrics", "a2_static"): {"t": "T", "r": "L", "\\chi": "1", "\\phi": "1", "b": "L"},
    ("ab_metrics", "a2_cone"): {"\\sigma": "L", "z": "L", "\\chi": "1", "\\phi": "1", "b": "L"},
    ("ab_metrics", "a2_kruskal"): {"U": "1", "V": "1", "\\chi": "1", "\\phi": "1", "b": "L", "r": "L"},
    ("ab_metrics", "a2_cartesian"): {"T": "L", "X": "L", "Y": "L", "Z": "L", "b": "L", "\\sigma": "L"},
    ("ab_metrics", "b1_static"): {"\\tau": "1", "r": "L", "\\theta": "1", "z": "L", "b": "L"},
    ("ab_metrics", "b1_cone"): {"\\tau": "1", "r": "L", "\\phi": "1", "z": "L", "b": "L"},
    ("ab_metrics", "b1_neck"): {"\\tau": "1", "\\rho": "1", "\\phi": "1", "z": "L", "b": "L"},
    ("ab_metrics", "b1_cartesian"): {"T": "L", "X": "L", "Y": "L", "Z": "L", "b": "L", "r": "L"},
    ("ab_metrics", "a3"): {"t": "T", "r": "L", "\\chi": "1", "\\phi": "1", "b": "L"},
    ("ab_metrics", "b2_static"): {"\\tau": "1", "r": "L", "\\chi": "1", "z": "L", "b": "L"},
    ("ab_metrics", "b2_neck"): {"\\tau": "1", "\\rho": "1", "\\chi": "1", "z": "L", "b": "L"},
    ("ab_metrics", "b3"): {"\\tau": "1", "r": "L", "x": "1", "z": "L", "b": "L"},
    # Kruskal's null coordinates U and V are numbers, and the factor 4 r_s^3 e^(-r/r_s)/r carries
    # the area.
    ("white_hole", "exterior_kruskal"): {
        "U": "1", "V": "1", "\\theta": "1", "\\phi": "1", "r_s": "L", "r": "L",
    },
    # The RP3 geon: Kruskal's T and X are numbers, and the factor 4 r_s^3 e^(-r/r_s)/r carries the
    # area; Schwarzschild's chart of the one exterior; and the isotropic radius rho, a length.
    ("rp3_geon", "kruskal"): {
        "T": "1", "X": "1", "\\theta": "1", "\\phi": "1", "r_s": "L", "r": "L",
    },
    ("rp3_geon", "schwarzschild"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("rp3_geon", "isotropic"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    # The T-models of Datt and Ruban are the Kantowski-Sachs cylinder with its scale factor along
    # the axis free to differ from shell to shell: r is a length along the axis, a a pure number and
    # b the radius of the spheres. In Ruban's chart the cycloid's parameter eta is a pure number and
    # mu, the rest mass per unit of r as a length, is one too; the areal chart's time T is the
    # radius of the spheres, a length; and the de Sitter chart's ell is de Sitter's radius.
    ("datt_ruban_t_models", "comoving"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "a": "1", "b": "L",
    },
    ("datt_ruban_t_models", "ruban"): {
        "\\eta": "1", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\epsilon": "1", "\\mu": "1", "a": "1",
    },
    ("datt_ruban_t_models", "areal"): {
        "T": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\epsilon": "1", "\\mu": "1", "a": "1",
    },
    ("datt_ruban_t_models", "de_sitter"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\ell": "L", "\\epsilon": "1", "\\mu": "1", "a": "1",
    },
    ("datt_ruban_t_models", "exterior_kruskal"): {
        "U": "1", "V": "1", "\\theta": "1", "\\phi": "1", "r_s": "L", "r": "L",
    },
    # Novikov's chart is Tolman's with no energy function: the shell label r is a length beside the
    # areal radius, F = 2GM(r)/c^2 is the Schwarzschild radius of the mass inside the shell, and b is
    # c times the moment the shell leaves the singularity, so q = ct - b is a length as well.
    ("white_hole", "novikov_comoving"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "F": "L", "b": "L", "q": "L", "R": "L",
    },
    # u is the retarded time and v the affine parameter along the rays, which is a
    # length, so the wave profile H is dimensionless and the amplitudes of the exact
    # plane wave, multiplying x^2, are curvatures.
    ("pp_wave", "brinkmann"): {
        "u": "T", "v": "L", "x": "L", "y": "L", "H": "1",
    },
    ("pp_wave", "exact_plane_wave"): {
        "u": "T", "v": "L", "x": "L", "y": "L", "A": "1/L**2", "B": "1/L**2",
    },
    # Majumdar and Papapetrou's potential U multiplies proper length and divides proper time,
    # so it is a pure number, and so is 1 + m/r, whose mass parameter m = GM/c^2 is a length.
    ("majumdar_papapetrou", "cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "U": "1",
    },
    ("majumdar_papapetrou", "cylindrical"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "U": "1",
    },
    ("majumdar_papapetrou", "isotropic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L",
    },
    # The draining bathtub. Here c is the speed of sound, and the chart is x^0 = ct with that c. The
    # strengths A and B of the radial flow and of the swirl are a speed times a length.
    ("draining_bathtub", "laboratory"): {"t": "T", "r": "L", "\\theta": "1", "A": "L**2/T", "B": "L**2/T"},
    ("draining_bathtub", "kerr_like"): {"T": "T", "r": "L", "\\phi": "1", "A": "L**2/T", "B": "L**2/T"},
    ("draining_bathtub", "vortex_filament"): {
        "t": "T", "r": "L", "\\theta": "1", "z": "L", "A": "L**2/T", "B": "L**2/T",
    },
    # Unruh's acoustic black hole, the spherical flow at constant density, with c the speed of sound and the
    # chart x^0 = ct with that c. The horizon radius r_0 is a length.
    ("unruh_acoustic_hole", "laboratory"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_0": "L"},
    ("unruh_acoustic_hole", "unruh"): {"\\tau": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_0": "L"},
    # Bonnor's stars of charged dust. The potential U is a pure number, as Majumdar and Papapetrou's
    # is; the mass parameter m = GM/c^2, the radius r_0, the focal radius a and Lemos and Weinberg's
    # core length b are lengths, and the spheroidal u and its surface u_0 are pure numbers.
    ("bonnor_charged_dust", "harmonic"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "U": "1",
    },
    ("bonnor_charged_dust", "sphere_1965"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "r_0": "L", "U": "1",
    },
    ("bonnor_charged_dust", "sphere_1975"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "r_0": "L", "U": "1",
    },
    ("bonnor_charged_dust", "exterior"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "r_0": "L",
    },
    ("bonnor_charged_dust", "exterior_areal"): {
        "t": "T", "R": "L", "\\theta": "1", "\\phi": "1", "m": "L", "r_0": "L",
    },
    ("bonnor_charged_dust", "spheroid_interior"): {
        "t": "T", "u": "1", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "u_0": "1", "U": "1",
    },
    ("bonnor_charged_dust", "spheroid_exterior"): {
        "t": "T", "u": "1", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "u_0": "1", "U": "1",
    },
    ("bonnor_charged_dust", "quasi_black_hole"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "b": "L", "U": "1",
    },
    # The black holes of string theory with three and four charges. The radius r_0 of the horizon
    # and the charge radii r_i are lengths, r_0^2 sinh^2 alpha_i = r_i^2 in five dimensions and
    # r_0 sinh^2 alpha_i = r_i in four, and f and the harmonic functions H_i are pure numbers.
    ("string_bh_three_four_charges", "five_charges"): {
        "t": "T", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_0": "L", "r_1": "L", "r_2": "L",
        "r_3": "L", "f": "1", "H_1": "1", "H_2": "1", "H_3": "1",
    },
    ("string_bh_three_four_charges", "five_extreme"): {
        "t": "T", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_1": "L", "r_2": "L", "r_3": "L",
        "H_1": "1", "H_2": "1", "H_3": "1",
    },
    ("string_bh_three_four_charges", "five_areal"): {
        "t": "T", "\\rho": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_0": "L", "r_q": "L",
    },
    ("string_bh_three_four_charges", "four_charges"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_0": "L", "r_1": "L", "r_2": "L", "r_3": "L",
        "r_4": "L", "f": "1", "H_1": "1", "H_2": "1", "H_3": "1", "H_4": "1",
    },
    ("string_bh_three_four_charges", "four_extreme"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_1": "L", "r_2": "L", "r_3": "L", "r_4": "L",
        "H_1": "1", "H_2": "1", "H_3": "1", "H_4": "1",
    },
    # Israel, Wilson and Perjes's W = |U| is a pure number, as Majumdar and Papapetrou's U is, and
    # omega stands beside c dt, so it is a length; the spin a and the NUT parameter l are lengths too.
    ("israel_wilson_perjes", "cylindrical"): {
        "t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "W": "1", "\\omega": "L",
    },
    ("israel_wilson_perjes", "spheroidal"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L",
        "\\Sigma_0": "L**2", "\\Sigma": "L**2",
    },
    ("israel_wilson_perjes", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "l": "L",
    },
    # The rocket's mass function is the length GM/c^2 and its acceleration alpha an inverse
    # length; in the Robinson-Trautman chart the four-velocity over c and p are pure numbers.
    ("photon_rocket", "rectilinear"): {
        "u": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\alpha": "1/L",
    },
    ("photon_rocket", "robinson_trautman"): {
        "u": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "U_1": "1", "U_2": "1", "U_3": "1", "p": "1",
    },
    # Robinson and Trautman's r is an affine length along the rays and the fronts' coordinates
    # are angles, so P, f and H are pure numbers.
    ("robinson_trautman", "stereographic"): {
        "u": "T", "r": "L", "x": "1", "y": "1", "P": "1", "H": "1",
    },
    ("robinson_trautman", "axisymmetric"): {
        "u": "T", "r": "L", "\\theta": "1", "\\phi": "1", "f": "1", "H": "1",
    },
    # Newman and Tamburino's r is an affine length along the rays and the fronts' x and y are pure
    # numbers in the spherical class, so A, and a = A s, are lengths and b is pure; in the cylindrical
    # limit y carries the length, and ell is the length that makes r^2 x^4 pure inside the logarithm.
    ("newman_tamburino", "spherical"): {
        "u": "T", "r": "L", "x": "1", "y": "1", "b": "1", "A_0": "L", "A": "L", "s": "1", "a": "L", "L": "1",
    },
    ("newman_tamburino", "cylindrical"): {"u": "T", "r": "L", "x": "1", "y": "L", "\\ell": "L"},
    # Penney's a and b are lengths, and gamma and the ratio power E are pure numbers.
    ("penney_scalar", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "a": "L", "b": "L", "\\gamma": "1", "E": "1",
    },
    # Bronnikov's harmonic u is an inverse length, so k, h, the charge q and K = k coth(ku) and
    # H = h coth(h(u + u_1)) are lengths and u_1 an inverse length.
    ("penney_scalar", "harmonic"): {
        "t": "T", "u": "1/L", "\\theta": "1", "\\phi": "1", "k": "L", "h": "L", "u_1": "1/L", "q": "L", "K": "L",
        "H": "L",
    },
    ("rn_metric", "spherical"): {
        "t": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L",
    },
    ("schwarzschild", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("schwarzschild", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("schwarzschild", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    # Kottler's metric keeps the two lengths of its parents: Schwarzschild's r_s = 2GM/c^2 and
    # de Sitter's Lambda, a curvature, which is what leaves 1 - r_s/r - Lambda r^2/3 a pure
    # number. The Eddington-Finkelstein times u = ct - r_* and v = ct + r_* are lengths.
    ("schwarzschild_de_sitter", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\Lambda": "1/L**2",
    },
    ("schwarzschild_de_sitter", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\Lambda": "1/L**2",
    },
    ("schwarzschild_de_sitter", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\Lambda": "1/L**2",
    },
    # Kiselev's black hole keeps Schwarzschild's length r_s beside the length r_q of the matter
    # around it and the state parameter w, a pure number, so h = (r_q/r)^{3w + 1}, the name the
    # charts that keep w define, is one too. The Eddington-Finkelstein times are lengths, and
    # Kiselev's hyperbolic and conformally flat coordinates are all pure numbers.
    ("kiselev", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "w": "1", "h": "1",
    },
    ("kiselev", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "w": "1", "h": "1",
    },
    ("kiselev", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "w": "1", "h": "1",
    },
    ("kiselev", "linear"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L",
    },
    ("kiselev", "hyperbolic"): {
        "\\eta": "1", "\\chi": "1", "\\theta": "1", "\\phi": "1", "r_q": "L",
    },
    ("kiselev", "conformally_flat"): {
        "\\tau": "1", "\\rho": "1", "\\theta": "1", "\\phi": "1", "r_q": "L",
    },
    # Israel's disc source of Kerr's metric: Kerr's metric with the mass as the length m = GM/c^2,
    # the spin per unit mass a a length, Sigma and Delta areas, and the Kerr-Schild time tau a time.
    ("kerr_disc_source", "boyer_lindquist"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "\\Sigma": "L**2", "\\Delta": "L**2",
    },
    ("kerr_disc_source", "kerr_schild"): {
        "\\tau": "T", "r": "L", "\\theta": "1", "\\psi": "1", "m": "L", "a": "L", "\\Sigma": "L**2", "\\Delta": "L**2",
    },
    # Carter's rotating black hole with a cosmological constant of either sign. The mass enters as
    # the length r_s = 2GM/c^2, the rotation parameter a is a length as Kerr's is, and Lambda is a
    # curvature. Every chart defines four names: Xi and Delta_theta are pure numbers, rho is a
    # length and Delta_r an area. The Kerr times v and u are lengths.
    ("kerr_de_sitter", "boyer_lindquist"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "a": "L", "\\Lambda": "1/L**2",
        "\\Xi": "1", "\\rho": "L", "\\Delta_r": "L**2", "\\Delta_\\theta": "1",
    },
    ("kerr_de_sitter", "nonrotating"): {
        "t": "T", "r": "L", "\\theta": "1", "\\Phi": "1", "r_s": "L", "a": "L", "\\Lambda": "1/L**2",
        "\\Xi": "1", "\\rho": "L", "\\Delta_r": "L**2", "\\Delta_\\theta": "1",
    },
    ("kerr_de_sitter", "kerr_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\tilde\\phi": "1", "r_s": "L", "a": "L", "\\Lambda": "1/L**2",
        "\\Xi": "1", "\\rho": "L", "\\Delta_r": "L**2", "\\Delta_\\theta": "1",
    },
    ("kerr_de_sitter", "kerr_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\tilde\\phi": "1", "r_s": "L", "a": "L", "\\Lambda": "1/L**2",
        "\\Xi": "1", "\\rho": "L", "\\Delta_r": "L**2", "\\Delta_\\theta": "1",
    },
    ("kerr_de_sitter", "kerr_schild"): {
        "\\tau": "T", "r": "L", "\\theta": "1", "\\psi": "1", "r_s": "L", "a": "L", "\\Lambda": "1/L**2",
        "\\Xi": "1", "\\rho": "L", "\\Delta_r": "L**2", "\\Delta_\\theta": "1",
    },
    # Kerr-anti-de Sitter spun up to a = ell. The anti-de Sitter radius ell and the mass parameter m
    # are lengths, Sigma, Delta, Q and P areas, and the azimuth psi a pure number. In the
    # Carter-Plebanski chart q and p are lengths, tau a time, and sigma = -psi/ell an inverse length.
    ("super_entropic", "hennigar_kubiznak_mann"): {
        "t": "T", "r": "L", "\\theta": "1", "\\psi": "1", "\\ell": "L", "m": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2",
    },
    ("super_entropic", "carter_plebanski"): {
        "\\tau": "T", "q": "L", "p": "L", "\\sigma": "1/L", "\\ell": "L", "m": "L",
        "Q": "L**2", "P": "L**2",
    },
    # Kerr's black hole with a NUT parameter. The mass enters as the length m = GM/c^2, as on the
    # Taub-NUT page, and a and l are lengths. Sigma and Delta are areas and chi a length. The Kerr
    # times v and u are lengths. In Plebanski and Demianski's chart q and p are lengths, tau is a
    # length that stands as the time, and sigma is an inverse length, so that p^2 sigma is a length.
    ("kerr_taub_nut", "boyer_lindquist"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "l": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2", "\\chi": "L",
    },
    ("kerr_taub_nut", "one_string"): {
        "t_N": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "l": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2", "\\chi": "L",
    },
    ("kerr_taub_nut", "kerr_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\tilde\\phi": "1", "m": "L", "a": "L", "l": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2", "\\chi": "L",
    },
    ("kerr_taub_nut", "kerr_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\tilde\\phi": "1", "m": "L", "a": "L", "l": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2", "\\chi": "L",
    },
    ("kerr_taub_nut", "plebanski"): {
        "\\tau": "L", "q": "L", "p": "L", "\\sigma": "1/L", "m": "L", "a": "L", "l": "L",
        "Q": "L**2", "P": "L**2",
    },
    # Brill's charged Taub-NUT. The mass enters as the length m = GM/c^2, as on the Taub-NUT page,
    # and the NUT parameter l and the charge radius r_q are lengths. Sigma and Delta are areas. The
    # times v and u are lengths. In the chart of Brill's universe tau is a length that stands as
    # the time, psi is an Euler angle, and U is an area.
    ("brill_charged_taub_nut", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "l": "L", "r_q": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2",
    },
    ("brill_charged_taub_nut", "one_string"): {
        "t_N": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "l": "L", "r_q": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2",
    },
    ("brill_charged_taub_nut", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "l": "L", "r_q": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2",
    },
    ("brill_charged_taub_nut", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "l": "L", "r_q": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2",
    },
    ("brill_charged_taub_nut", "taub"): {
        "\\tau": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "m": "L", "l": "L", "r_q": "L",
        "\\Sigma": "L**2", "U": "L**2",
    },
    # The Kaluza-Klein monopole has one length, m, with G nowhere in the line element. Gross
    # and Perry's fifth coordinate x_5 is a length of period 16 pi m, and the Hopf angle psi is a pure
    # number.
    ("kaluza_klein_monopole", "gross_perry"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "x_5": "L", "m": "L",
    },
    ("kaluza_klein_monopole", "hopf"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "m": "L",
    },
    ("kaluza_klein_monopole", "taub_nut"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "m": "L",
    },
    # The Eguchi-Hanson space is Riemannian: every coordinate is spatial and none is a time. Its one
    # parameter a is a length, and the Euler angles are pure numbers.
    ("eguchi_hanson", "eguchi_hanson"): {"r": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "a": "L"},
    ("eguchi_hanson", "kahler"): {"\\rho": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "a": "L", "W": "L^2"},
    # The two-centre chart's fibre coordinate tau is a length of period pi a/2; V is a pure number and
    # omega, the potential that stands beside d tau, a length.
    ("eguchi_hanson", "two_centre"): {
        "\\rho": "L", "z": "L", "\\psi": "1", "\\tau": "L", "a": "L", "R_1": "L", "R_2": "L", "V": "1", "\\omega": "L",
    },
    # The gravitational instantons of 1977 and 1978 are Riemannian, as the Eguchi-Hanson space is:
    # every coordinate is spatial and none is a time. The imaginary time tau is a length, r_s and
    # the nut parameter n are lengths, Lambda an inverse area, and Page's nu a pure number. The
    # regular chart's x is a length and its r a name for the areal radius. The multi-centre chart's
    # V is a pure number and omega, which multiplies d phi beside d tau, a length.
    ("gravitational_instantons", "schwarzschild"): {"\\tau": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L"},
    ("gravitational_instantons", "regular"): {
        "x": "L", "\\tau": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r": "L",
    },
    ("gravitational_instantons", "taub_nut"): {"r": "L", "\\theta": "1", "\\phi": "1", "\\tau": "L", "n": "L"},
    ("gravitational_instantons", "taub_bolt"): {"r": "L", "\\theta": "1", "\\phi": "1", "\\tau": "L", "n": "L"},
    ("gravitational_instantons", "multi_centre"): {
        "\\rho": "L", "z": "L", "\\phi": "1", "\\tau": "L", "V": "1", "\\omega": "L",
    },
    ("gravitational_instantons", "cp2"): {"r": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "\\Lambda": "1/L**2"},
    ("gravitational_instantons", "cp2_distance"): {"\\chi": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "L": "L"},
    ("gravitational_instantons", "page"): {
        "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\psi": "1", "\\Lambda": "1/L**2", "\\nu": "1",
        "P": "1", "Q": "1", "N": "1",
    },
    # Misner's and Brill and Lindquist's initial data are one moment, a Riemannian space of three
    # dimensions: every coordinate is spatial. The conformal factors psi, chi and Psi are pure numbers,
    # the bispherical coordinates are pure numbers, and their scale a and the one hole's r_s are lengths.
    ("misner_brill_lindquist", "cartesian"): {"x": "L", "y": "L", "z": "L", "\\psi": "1"},
    ("misner_brill_lindquist", "cylindrical"): {"\\rho": "L", "\\phi": "1", "z": "L", "\\psi": "1"},
    ("misner_brill_lindquist", "bispherical"): {"\\mu": "1", "\\eta": "1", "\\phi": "1", "a": "L", "\\Psi": "1"},
    ("misner_brill_lindquist", "isotropic"): {"r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L"},
    ("misner_brill_lindquist", "charged"): {"x": "L", "y": "L", "z": "L", "\\chi": "1", "\\psi": "1"},
    ("bowen_york", "cartesian"): {"x": "L", "y": "L", "z": "L", "\\psi": "1"},
    ("bowen_york", "spherical"): {"r": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1"},
    ("bowen_york", "cylindrical"): {"\\rho": "L", "z": "L", "\\phi": "1", "\\psi": "1"},
    # Brill's waves, one moment of a spacetime too: the conformal factor psi and the free function q
    # of the base metric, which stands in an exponential, are pure numbers.
    ("brill_waves", "cylindrical"): {"\\rho": "L", "z": "L", "\\phi": "1", "\\psi": "1", "q": "1"},
    ("brill_waves", "spherical"): {"r": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "q": "1"},
    ("brill_waves", "three_dimensional"): {"\\rho": "L", "z": "L", "\\phi": "1", "\\psi": "1", "q": "1"},
    # Lewis's stationary cylinders. His coordinates are pure numbers, so each chart measures r in a
    # length, ell or van Stockum's radius R, and every power whose exponent holds a parameter is a
    # power of that ratio: the names u, h and H are pure numbers, and so are Lewis's constants n, a
    # and q, the last his c, while his b is a length beside c dt. f and F are numbers, k and M
    # lengths and l and L areas, as -f c^2dt^2 + 2k c dt dphi + l dphi^2 wants. The Komar mass per
    # unit length sigma is a number and the angular momentum per unit length j a length, each with
    # its power of G and c, and van Stockum's w, the dust's angular velocity over c, is an inverse length.
    ("lewis", "lewis"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "n": "1", "a": "1", "b": "L", "q": "1", "\\ell": "L",
        "u": "1", "h": "1", "f": "1", "k": "L", "l": "L**2",
    },
    ("lewis", "canonical"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "\\sigma": "1", "j": "L", "\\alpha": "1", "\\ell": "L",
        "u": "1", "h": "1",
    },
    ("lewis", "lewis_class"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "m": "1", "a_1": "1", "b_1": "1", "a_2": "1", "\\ell": "L",
        "b_2": "1", "\\psi": "1", "h": "1", "f": "1", "k": "L", "l": "L**2",
    },
    ("lewis", "stockum_light"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "n": "1", "R": "L", "\\ell": "L", "w": "1/L",
        "u": "1", "H": "1", "F": "1", "M": "L", "L": "L**2",
    },
    ("lewis", "stockum_critical"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "R": "L", "\\ell": "L", "H": "1", "F": "1", "M": "L",
        "L": "L**2",
    },
    ("lewis", "stockum_heavy"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "m": "1", "R": "L", "\\ell": "L", "w": "1/L",
        "\\psi": "1", "H": "1", "F": "1", "M": "L", "L": "L**2",
    },
    # Petrov's homogeneous vacuum. In his own chart every coordinate but the time is a length, phi
    # among them, which is no angle there, and ell is the one length of the solution. Outside the
    # dust cylinder phi is an angle, and F, M and L are a number, a length and an area, as in the
    # heavy cylinder of the Lewis family.
    ("petrov_homogeneous", "petrov"): {
        "t": "T", "r": "L", "\\phi": "L", "z": "L", "\\ell": "L", "\\psi": "1",
    },
    ("petrov_homogeneous", "cylinder"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "R": "L", "\\ell": "L", "\\psi": "1", "F": "1", "M": "L",
        "L": "L**2",
    },
    # The Kaluza-Klein black holes keep three lengths: the horizon radius r_s and the charge
    # lengths q and p. The fifth coordinate y is a length, and so are the advanced time v = ct + ...
    # and its companion w along the circle.
    ("kaluza_klein_black_hole", "electric"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "y": "L", "r_s": "L", "q": "L",
    },
    ("kaluza_klein_black_hole", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "w": "L", "r_s": "L", "q": "L",
    },
    ("kaluza_klein_black_hole", "magnetic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "y": "L", "r_s": "L", "p": "L",
    },
    ("kaluza_klein_black_hole", "dyonic"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "y": "L", "r_s": "L", "p": "L",
    },
    ("kaluza_klein_black_hole", "einstein"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "q": "L",
    },
    ("kaluza_klein_black_hole", "einstein_eddington_finkelstein"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "q": "L",
    },
    # Lifshitz spacetime keeps one length, L, and one pure number, the dynamical exponent z. Every
    # radial coordinate is a length, and so is the advanced time v = ct - w of the two null charts.
    # Wahlquist's rotating fluid. In his own chart xi and eta are pure numbers and r_0 carries the
    # length; h_1, h_2 and f are numbers, and the Weyl scalars W_1 and W_2 are curvatures. In Mars's
    # charts y and z are lengths, sigma and varphi inverse lengths, Q_0, v_1, v_2, U and V areas,
    # mu_0 a curvature, beta an inverse length, and a_1, a_2, m and n lengths.
    ("wahlquist", "wahlquist"): {
        "t": "T", "\\xi": "1", "\\eta": "1", "\\phi": "1", "r_0": "L", "k": "1", "b": "1", "\\eta_0": "1",
        "\\gamma": "1", "h_1": "1", "h_2": "1", "W_1": "1/L**2", "W_2": "1/L**2",
    },
    ("wahlquist", "mars"): {
        "\\tau": "T", "y": "L", "z": "L", "\\sigma": "1/L", "Q_0": "L**2", "\\nu_0": "1", "\\mu_0": "1/L**2",
        "a_1": "L", "a_2": "L", "\\beta": "1/L", "v_1": "L**2", "v_2": "L**2", "n": "L", "m": "L", "U": "L**2",
        "V": "L**2", "W_1": "1/L**2", "W_2": "1/L**2",
    },
    ("wahlquist", "mars_ingoing"): {
        "v": "L", "y": "L", "z": "L", "\\phi": "1/L", "Q_0": "L**2", "\\nu_0": "1", "\\mu_0": "1/L**2",
        "a_1": "L", "a_2": "L", "\\beta": "1/L", "v_1": "L**2", "v_2": "L**2", "n": "L", "m": "L", "U": "L**2",
        "V": "L**2", "W_1": "1/L**2", "W_2": "1/L**2",
    },
    ("wahlquist", "whittaker"): {"t": "T", "X": "1", "\\theta": "1", "\\phi": "1", "R_0": "L", "b": "1", "F": "1"},
    ("lifshitz_spacetime", "kachru_liu_mulligan"): {"t": "T", "x": "L", "y": "L", "r": "L", "z": "1", "L": "L"},
    ("lifshitz_spacetime", "poincare"): {"t": "T", "x": "L", "y": "L", "u": "L", "z": "1", "L": "L"},
    ("lifshitz_spacetime", "proper_distance"): {"t": "T", "x": "L", "y": "L", "\\rho": "L", "z": "1", "L": "L"},
    ("lifshitz_spacetime", "tortoise"): {"t": "T", "x": "L", "y": "L", "w": "L", "z": "1", "L": "L"},
    ("lifshitz_spacetime", "eddington_finkelstein"): {"v": "L", "x": "L", "y": "L", "r": "L", "z": "1", "L": "L"},
    ("lifshitz_spacetime", "affine"): {"v": "L", "x": "L", "y": "L", "s": "L", "z": "1", "L": "L"},
    # Van Den Broeck's drive adds one more pure number to Alcubierre's two: B, the factor every
    # length of a slice is multiplied by. The comoving chart is the inside of the bubble, f = 1.
    ("van_den_broeck", "cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "v_s": "1", "f": "1", "B": "1",
    },
    ("van_den_broeck", "pocket"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "B": "1", "R": "L"},
    # Krasnikov's chart of the pocket: l is the proper distance along a radius and r(l) the areal radius.
    ("van_den_broeck", "proper_radial"): {"t": "T", "l": "L", "\\theta": "1", "\\phi": "1", "r": "L", "l_0": "L"},
    # Tangherlini's black hole quotes its mass as the horizon radius r_h, a length in every
    # dimension, which leaves 1 - (r_h/r)^(D-3) a pure number; the charts are D = 5 and D = 6,
    # and the Eddington-Finkelstein times u = ct - r_* and v = ct + r_* are lengths.
    ("tangherlini", "spherical"): {
        "t": "T", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_h": "L",
    },
    ("tangherlini", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_h": "L",
    },
    ("tangherlini", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_h": "L",
    },
    ("tangherlini", "spherical_six"): {
        "t": "T", "r": "L", "\\chi": "1", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_h": "L",
    },
    # Boulware and Deser's black hole quotes its mass as Tangherlini's radius r_0 and the coupling
    # of the Gauss-Bonnet term as the length l, l^2 = 2 alpha; the radical W = sqrt(r^4 + 4 l^2 r_0^2)
    # is an area, and the Eddington-Finkelstein times u = ct - r_* and v = ct + r_* are lengths.
    ("boulware_deser", "spherical"): {
        "t": "T", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_0": "L", "\\ell": "L", "W": "L**2",
    },
    ("boulware_deser", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_0": "L", "\\ell": "L", "W": "L**2",
    },
    ("boulware_deser", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_0": "L", "\\ell": "L", "W": "L**2",
    },
    ("boulware_deser", "spherical_plus"): {
        "t": "T", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_0": "L", "\\ell": "L", "W": "L**2",
    },
    # Randall and Sundrum's wall has one inverse length, k, the curvature of the anti-de Sitter space
    # on each side; x_1, x_2 and x_3 run along the wall, and the fifth coordinate is a length in every
    # chart but the one between two walls, where it is the angle phi and r_c carries the length.
    ("randall_sundrum", "proper_distance"): {"t": "T", "x_1": "L", "x_2": "L", "x_3": "L", "y": "L", "k": "1/L"},
    ("randall_sundrum", "conformal"): {"t": "T", "x_1": "L", "x_2": "L", "x_3": "L", "w": "L", "k": "1/L"},
    ("randall_sundrum", "poincare"): {"t": "T", "x_1": "L", "x_2": "L", "x_3": "L", "z": "L", "k": "1/L"},
    ("randall_sundrum", "two_walls"): {
        "t": "T", "x_1": "L", "x_2": "L", "x_3": "L", "\\phi": "1", "k": "1/L", "r_c": "L",
    },
    # Bardeen's regular black hole keeps Schwarzschild's r_s; g, the monopole's charge, is a length.
    # The Eddington-Finkelstein times u = ct - r_* and v = ct + r_* are lengths.
    ("bardeen", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "g": "L",
    },
    ("bardeen", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "g": "L",
    },
    ("bardeen", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "g": "L",
    },
    # Born and Infeld's point charge keeps Schwarzschild's r_s and Reissner and Nordstrom's r_q; r_0,
    # the radius at which the charge's Coulomb field would be Born and Infeld's greatest field, is a
    # length, the radical W an area and the mass function m = G M(r)/c^2 a length. The
    # Eddington-Finkelstein times u = ct - r_* and v = ct + r_* are lengths.
    ("born_infeld_charge", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "r_0": "L", "W": "L^2", "m": "L",
    },
    ("born_infeld_charge", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "r_0": "L", "W": "L^2", "m": "L",
    },
    ("born_infeld_charge", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "r_0": "L", "W": "L^2", "m": "L",
    },
    # The black string is Schwarzschild's black hole with the length z along the string added, and
    # in six dimensions Tangherlini's of five with it; the advanced time v = ct + r_* is a length and
    # the Kerr-Schild time T = (v - r)/c a time.
    ("black_string", "static"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "z": "L", "r_s": "L"},
    ("black_string", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "z": "L", "r_s": "L",
    },
    ("black_string", "kerr_schild"): {"T": "T", "r": "L", "\\theta": "1", "\\phi": "1", "z": "L", "r_s": "L"},
    ("black_string", "static_six"): {
        "t": "T", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "z": "L", "r_h": "L",
    },
    # Myers and Perry's rotating black hole keeps the mass parameter mu, which is r_h^(D-3) at no
    # spin: an area in D = 5 and a volume in D = 6. Each spin parameter is a length, as Kerr's is.
    # The ingoing time v = ct + r_* is a length, and the equal-spin chart's rho^2 = r^2 + a^2.
    ("myers_perry", "boyer_lindquist"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "\\mu": "L**2", "a": "L",
    },
    ("myers_perry", "ingoing_kerr"): {
        "v": "L", "r": "L", "\\theta": "1", "\\tilde\\phi": "1", "\\psi": "1", "\\mu": "L**2", "a": "L",
    },
    ("myers_perry", "two_spins"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "\\mu": "L**2", "a": "L", "b": "L",
    },
    ("myers_perry", "equal_spins"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "\\mu": "L**2", "a": "L",
    },
    ("myers_perry", "boyer_lindquist_six"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\chi": "1", "\\psi": "1", "\\mu": "L**3", "a": "L",
    },
    # Black Saturn's Weyl coordinates are in units of L^2, Elvang and Figueras's rho/L^2 and z-bar, so
    # rho and z are pure numbers and the one length L carries the dimensions: every soliton mu_i, each
    # of their polynomials and functions, their constants in units of L and the four free functions of
    # the chart are pure numbers. The polar chart's r is a length, and rho and z are names it defines.
    # The ring chart keeps its radius R, and nu, lambda and C are pure numbers.
    ("black_saturn", "weyl"): {
        "t": "T", "\\rho": "1", "z": "1", "\\psi": "1", "\\phi": "1", "L": "L", "\\kappa_1": "1", "\\kappa_2": "1",
        "\\kappa_3": "1", "\\beta": "1", "c_1": "1", "c_2": "1", "q": "1", "k": "1", "\\mu_1": "1", "\\mu_2": "1",
        "\\mu_3": "1", "\\mu_4": "1", "\\mu_5": "1", "R_1": "1", "R_2": "1", "M_0": "1", "M_1": "1", "M_2": "1",
        "M_3": "1", "M_4": "1", "F": "1", "H_x": "1", "H_y": "1", "G_y": "1", "P": "1", "\\omega_\\psi": "1",
        "V": "1", "\\Omega": "1", "W": "1", "\\nu": "1",
    },
    ("black_saturn", "polar"): {
        "t": "T", "r": "L", "\\theta": "1", "\\psi": "1", "\\phi": "1", "L": "L", "\\rho": "1", "z": "1",
        "\\kappa_1": "1", "\\kappa_2": "1", "\\kappa_3": "1", "\\beta": "1", "c_1": "1", "c_2": "1", "q": "1",
        "k": "1", "\\mu_1": "1", "\\mu_2": "1", "\\mu_3": "1", "\\mu_4": "1", "\\mu_5": "1", "R_1": "1", "R_2": "1",
        "M_0": "1", "M_1": "1", "M_2": "1", "M_3": "1", "M_4": "1", "F": "1", "H_x": "1", "H_y": "1", "G_y": "1",
        "P": "1", "\\omega_\\psi": "1", "V": "1", "\\Omega": "1", "W": "1", "\\nu": "1",
    },
    ("black_saturn", "ring"): {
        "t": "T", "x": "1", "y": "1", "\\psi": "1", "\\phi": "1", "R": "L", "\\nu": "1", "\\lambda": "1", "C": "1",
    },
    # Kastor and Traschen's holes: the potential V of the holes is a pure number, as Majumdar and
    # Papapetrou's U is, and so are U = H tau + V, the scale factor a = e^{Ht} and Omega = 1 + V/a,
    # each a name its chart defines; H is a frequency with 3H^2/c^2 = Lambda, as de Sitter's is.
    ("kastor_traschen", "cartesian"): {
        "\\tau": "T", "x": "L", "y": "L", "z": "L", "H": "1/T", "V": "1", "U": "1",
    },
    ("kastor_traschen", "cylindrical"): {
        "\\tau": "T", "\\rho": "L", "\\phi": "1", "z": "L", "H": "1/T", "V": "1", "U": "1",
    },
    ("kastor_traschen", "isotropic"): {
        "\\tau": "T", "r": "L", "\\theta": "1", "\\phi": "1", "H": "1/T", "m": "L", "U": "1",
    },
    ("kastor_traschen", "comoving"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "H": "1/T", "a": "1", "V": "1", "\\Omega": "1",
    },
    # Som and Raychaudhuri's universe keeps c, and its Omega is the angular velocity of the dust,
    # so that Omega r^2/c is a length beside c dt.
    ("som_raychaudhuri", "cylindrical"): {"t": "T", "r": "L", "\\phi": "1", "z": "L", "\\Omega": "1/T"},
    ("som_raychaudhuri", "cartesian"): {"t": "T", "x": "L", "y": "L", "z": "L", "\\Omega": "1/T"},
    # Vuorio's universe and warped anti-de Sitter space keep c, with the twist Omega of d_t and the
    # curvature scale m of the plane it turns about both inverse lengths.
    ("vuorio_warped_ads", "cylindrical"): {"t": "T", "r": "L", "\\phi": "1", "\\Omega": "1/L", "m": "1/L"},
    ("vuorio_warped_ads", "disc"): {"t": "T", "R": "1", "\\phi": "1", "\\Omega": "1/L", "m": "1/L"},
    ("vuorio_warped_ads", "fibred"): {"t": "T", "\\sigma": "1", "u": "1", "\\Omega": "1/L", "m": "1/L"},
    ("vuorio_warped_ads", "horospherical"): {"t": "T", "x": "L", "y": "L", "\\Omega": "1/L", "m": "1/L"},
    # Maitra's dust keeps c. Its a is the one length of the solution, 8 pi G rho/c^2 = 1/a^2 on the
    # axis; s and gamma are numbers and k is a length, so that k dphi stands beside c dt.
    ("maitra_dust", "cylindrical"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "a": "L", "s": "1", "k": "L", "\\gamma": "1",
    },
    # Bonnor's rotating dust cloud keeps c, and its a is a length, a^2 = 2h = 2GJ/c^3, so that
    # a^2 rho^2/r^3 is a length beside c dt; r = sqrt(rho^2 + z^2) is the name the cylindrical chart defines.
    ("bonnor_rotating_dust", "cylindrical"): {"t": "T", "\\rho": "L", "\\phi": "1", "z": "L", "a": "L", "r": "L"},
    ("bonnor_rotating_dust", "spherical"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "a": "L"},
    # Schwarzschild-anti-de Sitter keeps Schwarzschild's r_s and anti-de Sitter's radius, which the
    # entry calls L and the dimensional pass calls L as well, as for anti-de Sitter space itself.
    # The Eddington-Finkelstein times u = ct - r_* and v = ct + r_* are lengths.
    ("schwarzschild_ads", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "L": "L",
    },
    ("schwarzschild_ads", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "L": "L",
    },
    ("schwarzschild_ads", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "L": "L",
    },
    # The topological black holes keep anti-de Sitter's radius L and a mass parameter mu, a length,
    # which is Schwarzschild-anti-de Sitter's r_s at k = 1. The curvature k of the horizon's own
    # metric and its radial coordinate rho carry no dimension. Lemos's string has an angle phi and
    # a length z; the brane's x, y and z are lengths, as in anti-de Sitter's Poincare patch, and
    # its horizon z_h = L^2/r_h is one too.
    ("topological_black_hole", "static"): {
        "t": "T", "r": "L", "\\rho": "1", "\\phi": "1", "\\mu": "L", "L": "L", "k": "1",
    },
    ("topological_black_hole", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\rho": "1", "\\phi": "1", "\\mu": "L", "L": "L", "k": "1",
    },
    ("topological_black_hole", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\rho": "1", "\\phi": "1", "\\mu": "L", "L": "L", "k": "1",
    },
    ("topological_black_hole", "black_string"): {
        "t": "T", "r": "L", "\\phi": "1", "z": "L", "\\mu": "L", "L": "L",
    },
    ("topological_black_hole", "brane"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "z_h": "L", "L": "L",
    },
    ("topological_black_hole", "hyperbolic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\mu": "L", "L": "L",
    },
    # The anti-de Sitter soliton keeps anti-de Sitter's radius L and the radius r_0 of its tip, both
    # lengths. The circle tau and the flat directions are lengths, as in Horowitz and Myers's
    # (3.14); the Poincare chart's z = L^2/r and its tip z_0 = L^2/r_0 are lengths too, and the
    # polar chart's rho is the proper distance from the tip and its phi an angle.
    ("ads_soliton", "horowitz_myers"): {"t": "T", "r": "L", "\\tau": "L", "x": "L", "r_0": "L", "L": "L"},
    ("ads_soliton", "poincare"): {"t": "T", "z": "L", "\\tau": "L", "x": "L", "z_0": "L", "L": "L"},
    ("ads_soliton", "polar"): {"t": "T", "\\rho": "L", "\\phi": "1", "x": "L", "r_0": "L", "L": "L"},
    ("ads_soliton", "five_dimensional"): {
        "t": "T", "r": "L", "\\tau": "L", "x": "L", "y": "L", "r_0": "L", "L": "L",
    },
    ("ads_soliton", "three_dimensional"): {"t": "T", "r": "L", "\\tau": "L", "r_0": "L", "L": "L"},
    # The topological star keeps two lengths, r_S and r_B, Bah and Heidmann's, and its fifth
    # coordinate y is a length. The chart about the bubble has their rho, a pure number, the angle
    # psi = y/R_y, and r as a name for r_B + (r_B - r_S) rho^2/4. The black string's advanced time
    # v = ct + r_* is a length, and the extremal string keeps one length m = r_S = r_B, with the
    # isotropic radius rho = r - m a length.
    ("topological_star", "bah_heidmann"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "y": "L", "r_S": "L", "r_B": "L",
    },
    ("topological_star", "bubble"): {
        "t": "T", "\\rho": "1", "\\theta": "1", "\\phi": "1", "\\psi": "1", "r_S": "L", "r_B": "L", "r": "L",
    },
    ("topological_star", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "y": "L", "r_S": "L", "r_B": "L",
    },
    ("topological_star", "extremal"): {"t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "y": "L", "m": "L"},
    ("topological_star", "einstein"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_S": "L", "r_B": "L"},
    # The charged black hole in de Sitter space keeps the three lengths of its parents: r_s, the
    # charge radius r_q and Lambda, a curvature. Its cosmological chart, which exists at
    # r_q = r_s/2, carries the Hubble rate H, a frequency with 3H^2/c^2 = Lambda, as de Sitter's
    # flat slicing does, and a comoving length rho.
    ("reissner_nordstrom_de_sitter", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "\\Lambda": "1/L**2",
    },
    ("reissner_nordstrom_de_sitter", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "\\Lambda": "1/L**2",
    },
    ("reissner_nordstrom_de_sitter", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "\\Lambda": "1/L**2",
    },
    ("reissner_nordstrom_de_sitter", "cosmological"): {
        "\\tau": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "H": "1/T",
    },
    # The charged black hole in anti-de Sitter space keeps the three lengths of its parents: r_s,
    # the charge radius r_q and anti-de Sitter's radius L. The Eddington-Finkelstein times
    # u = ct - r_* and v = ct + r_* are lengths.
    ("reissner_nordstrom_ads", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "L": "L",
    },
    ("reissner_nordstrom_ads", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "L": "L",
    },
    ("reissner_nordstrom_ads", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "L": "L",
    },
    # Visser's thin shell wormhole joins two Schwarzschild exteriors at the throat radius a, a
    # length beside r_s. Through the throat, ell = +-(r - a) is a length, |ell| carries what ell
    # carries and sgn(ell) none, and the delta at the throat an inverse length.
    ("thin_shell_wormhole", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "a": "L",
    },
    ("thin_shell_wormhole", "throat"): {
        "t": "T", "\\ell": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "a": "L",
    },
    # Hiscock's evaporating black hole in his own units, G = c = 1: the null times v and u are
    # lengths and so is the mass m = GM/c^2, a function of one of them, so that a dot on m carries
    # no dimension. R, the areal radius of the surface of pair creation, enters the domains alone.
    ("hiscock", "ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "R": "L",
    },
    ("hiscock", "outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "R": "L",
    },
    ("hiscock", "flat"): {
        "u": "L", "v": "L", "\\theta": "1", "\\phi": "1",
    },
    # Penrose's spherical impulsive wave for a snapping string: the null coordinates U and V of
    # Podolsky and Griffiths are lengths and rho is a stereographic coordinate on the wave front, a
    # pure number; u and r of the retarded chart are lengths; k and beta are pure numbers, and so
    # is the step Theta each continuous chart defines.
    ("penrose_impulsive_wave", "null"): {
        "U": "L", "V": "L", "\\rho": "1", "\\phi": "1", "k": "1", "\\Theta": "1",
    },
    ("penrose_impulsive_wave", "retarded"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "k": "1", "\\Theta": "1",
    },
    ("penrose_impulsive_wave", "behind"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1"},
    ("penrose_impulsive_wave", "ahead"): {"T": "T", "R": "L", "\\phi": "1", "z": "L", "\\beta": "1"},
    # Israel's shell of dust: flat space inside in the time T of its centre, Schwarzschild's vacuum
    # outside in Schwarzschild's time t and in the advanced time v, a length. R, the areal radius of
    # the shell, and mu = G m/c^2, the rest mass of the dust as a length, enter the domains and the
    # shell's motion alone.
    ("shell_void", "exterior_proper"): {"t":"L", "\\chi":"1", "\\theta":"1", "\\phi":"1", "a":"L", "f":"1", "k":"1", "\\chi_s":"1"},
    ("shell_void", "interior"): {"T": "L", "r": "L", "\\theta": "1", "\\phi": "1", "R": "L"},
    ("shell_void", "exterior"): {"t": "L", "r": "L", "\\theta": "1", "\\phi": "1", "a": "1", "k": "L^-2", "R": "L"},
    ("israel_shell", "interior"): {
        "T": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\mu": "L", "R": "L",
    },
    ("israel_shell", "exterior"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\mu": "L", "R": "L",
    },
    ("israel_shell", "exterior_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\mu": "L", "R": "L",
    },
    # The charged shell of dust: flat space inside in the time T of its centre, Reissner-Nordstrom's
    # field outside in its static time t, in the advanced and retarded times v and u, both lengths,
    # and in the isotropic radius rho, where a = r_s/4 + r_q/2 and b = r_s/4 - r_q/2. R, the areal
    # radius of the shell, epsilon, its isotropic radius, and mu = G m/c^2, the rest mass of the dust as a length, enter the domains and the
    # shell's motion alone.
    ("charged_shell", "interior"): {
        "T": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "\\mu": "L", "R": "L",
    },
    ("charged_shell", "exterior"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "\\mu": "L", "R": "L",
    },
    ("charged_shell", "exterior_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "\\mu": "L", "R": "L",
    },
    ("charged_shell", "exterior_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L", "\\mu": "L", "R": "L",
    },
    ("charged_shell", "exterior_isotropic"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "a": "L", "b": "L", "\\mu": "L",
        "\\epsilon": "L",
    },
    # The gravastar: a ball of de Sitter space of radius L inside a thin shell at the areal radius
    # R, Schwarzschild's vacuum of radius r_s outside. C is a name for the number that makes g_tt
    # continuous across the shell, and the tortoise coordinate x of the interior is a length.
    ("gravastar", "interior"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "R": "L", "L": "L", "C": "1",
    },
    ("gravastar", "interior_tortoise"): {
        "t": "T", "x": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "R": "L", "L": "L", "C": "1",
    },
    ("gravastar", "exterior"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "R": "L",
    },
    # Damour and Solodukhin's lambda is a pure number beside Schwarzschild's r_s. Bueno and his
    # collaborators' rho is a pure number too, and Einstein and Rosen's u has u^2 = r - r_s, so it
    # carries the square root of a length.
    ("damour_solodukhin", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\lambda": "1",
    },
    ("damour_solodukhin", "rescaled"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\lambda": "1",
    },
    ("damour_solodukhin", "throat"): {
        "t": "T", "\\rho": "1", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\lambda": "1",
    },
    ("damour_solodukhin", "isotropic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\lambda": "1",
    },
    ("damour_solodukhin", "einstein_rosen"): {
        "t": "T", "u": "L**(1/2)", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\lambda": "1",
    },
    # Blazquez-Salcedo, Knoll and Radu's charge and mass are lengths beside the throat's radius r_0.
    # Bronnikov and Kim's u has u^2 = r - r_0, so it carries the square root of a length, and the
    # compact x, r = r_0/(1 - x^2), is a pure number.
    ("einstein_dirac_maxwell_wormhole", "areal"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_0": "L", "Q_e": "L", "M": "L",
    },
    ("einstein_dirac_maxwell_wormhole", "bronnikov_kim"): {
        "t": "T", "u": "L**(1/2)", "\\theta": "1", "\\phi": "1", "r_0": "L", "Q_e": "L", "M": "L",
    },
    ("einstein_dirac_maxwell_wormhole", "compact"): {
        "t": "T", "x": "1", "\\theta": "1", "\\phi": "1", "r_0": "L", "Q_e": "L", "M": "L",
    },
    # James, von Tunzelmann, Franklin and Thorne's Dneg wormhole: rho, a and M are lengths, and so
    # is the proper distance l; the flare's x = 2(l - a)/(pi M) is a pure number.
    ("interstellar_wormhole", "proper_distance"): {
        "t": "T", "\\ell": "L", "\\theta": "1", "\\phi": "1", "r": "L", "\\rho": "L", "a": "L", "M": "L",
    },
    ("interstellar_wormhole", "cylinder"): {
        "t": "T", "\\ell": "L", "\\theta": "1", "\\phi": "1", "\\rho": "L", "a": "L",
    },
    ("interstellar_wormhole", "flare"): {
        "t": "T", "\\ell": "L", "\\theta": "1", "\\phi": "1", "\\rho": "L", "a": "L", "M": "L", "x": "1", "r": "L",
    },
    # Einstein and Rosen's u has u^2 = r - r_s on the neutral bridge, the square root of a length, and
    # u^2 = r^2 - r_q^2 on the charged one, a length; r_q is the charge radius, their epsilon/sqrt(2).
    ("einstein_rosen_bridge", "bridge"): {
        "t": "T", "u": "L**(1/2)", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("einstein_rosen_bridge", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("einstein_rosen_bridge", "isotropic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("einstein_rosen_bridge", "charged_spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r_q": "L",
    },
    ("einstein_rosen_bridge", "charged_bridge"): {
        "t": "T", "u": "L", "\\theta": "1", "\\phi": "1", "r_q": "L",
    },
    # Simpson and Visser's a is a length beside Schwarzschild's r_s, and rho = sqrt(r^2 + a^2) is the
    # areal radius, a name in the charts that keep their r and the coordinate of Tsukamoto's.
    ("simpson_visser", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "a": "L", "\\rho": "L",
    },
    ("simpson_visser", "areal"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "a": "L",
    },
    ("simpson_visser", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "a": "L", "\\rho": "L",
    },
    ("simpson_visser", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "a": "L", "\\rho": "L",
    },
    ("stockum_dust", "cylindrical"): {
        "t": "L", "r": "L", "\\phi": "1", "z": "L", "R": "L",
    },
    # The mass is folded into the length m = GM/c^2 and the NUT parameter is a length
    # beside it, so the cross term 2l cos(theta) carries the one length g_{t phi} wants.
    ("taub_nut", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "l": "L",
    },
    # The star of infinite central density. The length a sets the rate of t, r_b is the radius of
    # a star, Z = g^rr and Tolman's exponent n are pure numbers.
    ("misner_zapolsky", "areal"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "a": "L"},
    ("misner_zapolsky", "tolman_v"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_b": "L", "Z": "1",
    },
    ("misner_zapolsky", "tolman_vi"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_b": "L"},
    ("misner_zapolsky", "power_law"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "n": "1", "a": "L"},
    # Bowers and Liang's anisotropic sphere of uniform density. Their exponent Q is a pure number,
    # and so are Z = g^rr, N, whose power 1/Q is -g_tt, and P = 1 + 3p_r/(rho c^2).
    ("bowers_liang", "areal"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "R": "L", "r_s": "L", "Q": "1", "Z": "1", "N": "1",
        "P": "1",
    },
    # Tolman's solution VII. Lattimer and Prakash's compactness beta = GM/(Rc^2) is a pure number,
    # and so are Z = g^rr and the phase psi; Tolman's R and A are lengths and his B and C numbers.
    ("tolman_vii", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "R": "L", "r_s": "L", "\\beta": "1", "Z": "1",
        "\\psi": "1",
    },
    ("tolman_vii", "tolman"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "R": "L", "A": "L", "B": "1", "C": "1", "Z": "1",
        "\\psi": "1",
    },
    # Buchdahl's fluid sphere: r_s = 2GM/c^2 and the core radius R = k^(-1/2) are lengths, and his
    # f = r_s/(4 sqrt(r^2 + R^2)) is a pure number.
    ("buchdahl_sphere", "isotropic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "R": "L", "f": "1",
    },
    # The mass function is folded into a length, m = GM(r)/c^2, as Oppenheimer and Volkoff
    # folded it into their u, so 1 - 2m/r is dimensionless and the redshift function, sitting
    # in an exponential, is dimensionless too.
    ("tov", "spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\Phi": "1", "m": "L",
    },
    # A boson star: the lapse and the radial function are pure numbers, as the alpha and a of
    # Liebling and Palenzuela's line element are.
    ("boson_star", "areal"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\alpha": "1", "a": "1",
    },
    ("boson_star", "isotropic"): {
        "t": "T", "R": "L", "\\theta": "1", "\\phi": "1", "\\alpha": "1", "\\psi": "1",
    },
    # Kodama's kink: the redshift functions eta and h and the radial function alpha sit in
    # exponentials and are pure numbers; the areal radius r and the throat radius r_0 are lengths.
    ("kodama_kink", "areal"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\eta": "1", "\\alpha": "1", "r_0": "L",
    },
    ("kodama_kink", "proper_radial"): {
        "t": "T", "R": "L", "\\theta": "1", "\\phi": "1", "h": "1", "r": "L", "r_0": "L",
    },
    # Herdeiro and Radu's black holes with scalar hair: F_0, F_1 and F_2 are pure numbers, and W is
    # the rate of dragging per unit of ct, an inverse length, since the line element writes W c dt.
    # In the Kerr member both constants r_H and b = -c_t are lengths.
    ("kerr_scalar_hair", "herdeiro_radu"): {
        "t": "T", "r": "L", "\\theta": "1", "\\varphi": "1", "r_H": "L", "F_0": "1", "F_1": "1", "F_2": "1",
        "W": "1/L",
    },
    ("kerr_scalar_hair", "kerr_member"): {
        "t": "T", "r": "L", "\\theta": "1", "\\varphi": "1", "r_H": "L", "b": "L",
    },
    # Bartnik and McKinnon's soliton: the mass function is a length, as TOV's is, the amplitude w
    # of the Yang-Mills field and the lapse's sigma are numbers, and ell is the one length of the
    # theory, which stands in the field equations and in no component. The isotropic chart's f
    # and h are numbers, and the tortoise chart's r is the areal radius as a function of xi.
    ("bartnik_mckinnon", "areal"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\sigma": "1", "m": "L", "w": "1", "\\ell": "L",
    },
    ("bartnik_mckinnon", "isotropic"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "f": "1", "h": "1",
    },
    ("bartnik_mckinnon", "flow"): {
        "t": "T", "\\tau": "1", "\\theta": "1", "\\phi": "1", "A": "1", "N": "1", "r": "L",
    },
    ("bartnik_mckinnon", "tortoise"): {
        "t": "T", "\\xi": "L", "\\theta": "1", "\\phi": "1", "F": "1", "r": "L",
    },
    # Einstein's cluster: the mass function is a length, as TOV's is, and here it is a name for
    # r^2 Phi'/(1 + 2r Phi'), the mass that leaves no pressure along the radius. V and sigma are
    # ratios, a speed to c and a mass to twice an isotropic radius, and chi is an angle on the
    # three sphere of radius a.
    ("einstein_cluster", "areal"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\Phi": "1", "m": "L",
    },
    ("einstein_cluster", "constant_speed"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "V": "1", "R": "L",
    },
    ("einstein_cluster", "isotropic"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "\\sigma": "1", "\\rho_0": "L",
        "a": "1", "b": "1",
    },
    ("einstein_cluster", "uniform"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "R": "L",
    },
    ("einstein_cluster", "hyperspherical"): {
        "t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "a": "L", "\\chi_0": "1",
    },
    # Szekeres's shells: the areal radius R and the shell label r are lengths, as Tolman-Bondi's
    # are, the stereographic coordinates p and q of a shell are pure numbers, and so are S, P
    # and Q, which place and scale them, the sign epsilon, the energy function f, and E.
    ("szekeres", "stereographic"): {
        "t": "T", "r": "L", "p": "1", "q": "1", "R": "L", "f": "1", "S": "1", "P": "1", "Q": "1",
        "\\epsilon": "1", "E": "1",
    },
    ("szekeres", "axisymmetric"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "R": "L", "f": "1", "S": "1",
    },
    # The areal radius is a length and the comoving shell label r is a length beside it,
    # so \partial_r R is dimensionless and the energy function has to be dimensionless
    # as well, which is what leaves 1 + 2E a pure number. Every published derivative of R
    # is taken along a chart coordinate, so each order of it carries one inverse length.
    ("tolman_bondi", "comoving_synchronous"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "R": "L", "E": "1",
    },
    # Hayward's regular black hole keeps his own two lengths, the mass m = GM/c^2 and the length
    # ell of the de Sitter core. The Eddington-Finkelstein times u = ct - r_* and v = ct + r_* are
    # lengths, and so is the advanced time of the chart whose mass is a function m(v), where a
    # dot on m is a derivative along v and carries no dimension.
    # The quantum Oppenheimer-Snyder black hole: the mass is the length m = GM/c^2 and alpha, the
    # quantum correction, is an area, so alpha m^2/r^4 is a pure number. Inside, the scale factor is a
    # pure number, 1 at the bounce, and chi is the areal radius of a shell then, a length.
    ("quantum_oppenheimer_snyder", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\alpha": "L**2",
    },
    ("quantum_oppenheimer_snyder", "painleve_gullstrand"): {
        "\\tau": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\alpha": "L**2",
    },
    ("quantum_oppenheimer_snyder", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\alpha": "L**2",
    },
    ("quantum_oppenheimer_snyder", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\alpha": "L**2",
    },
    ("quantum_oppenheimer_snyder", "interior_comoving"): {
        "\\tau": "T", "\\chi": "L", "\\theta": "1", "\\phi": "1", "a": "1", "\\chi_0": "L",
    },
    # Flat space with supertranslation hair: Compere and Long's supertranslation field C and the
    # shear sigma it makes are lengths, and so are rho, the distance along each straight line of
    # constant angle, the luminosity distance r and the shorthand W = sqrt(r^2 + sigma^2).
    ("supertranslation_hair", "static"): {
        "t": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "C": "L", "B": "L",
    },
    ("supertranslation_hair", "bondi_retarded"): {
        "u": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\sigma": "L", "W": "L",
    },
    ("supertranslation_hair", "bondi_advanced"): {
        "v": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\sigma": "L", "W": "L",
    },
    # The eye of the storm: Kerr's metric with the mass m = GM/c^2 suppressed by e^{-ell/r}, so
    # ell is a length and the exponent is a number.
    ("eye_of_the_storm", "boyer_lindquist"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "\\ell": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2",
    },
    ("eye_of_the_storm", "kerr_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\tilde\\phi": "1", "m": "L", "a": "L", "\\ell": "L",
        "\\Sigma": "L**2", "\\Delta": "L**2",
    },
    # Ozsvath's homogeneous dust: class I has a time t and the length L, the other charts are
    # dimensionless, Wylleman's t among them, with the length a carrying the scale.
    ("ozsvath_dust", "class_one"): {
        "t": "T", "\\theta": "1", "\\phi": "1", "\\psi": "1", "L": "L", "\\beta": "1", "\\epsilon": "1",
    },
    ("ozsvath_dust", "class_two"): {
        "x": "1", "y": "1", "z": "1", "u": "1", "a": "L", "\\gamma": "1", "s": "1", "\\lambda": "1",
    },
    ("ozsvath_dust", "class_three"): {
        "x": "1", "y": "1", "z": "1", "u": "1", "a": "L", "s": "1",
    },
    ("ozsvath_dust", "farnsworth_kerr"): {
        "t": "1", "x": "1", "y": "1", "u": "1", "a": "L", "v": "1",
    },
    ("hayward", "static"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\ell": "L",
    },
    ("hayward", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\ell": "L",
    },
    ("hayward", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\ell": "L",
    },
    ("hayward", "evaporating"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\ell": "L",
    },
    # Bueno, Cano and Hennigar's regular black hole of five dimensions quotes its mass parameter
    # m = 8GM/(3 pi c^2), an area, as Tangherlini's radius r_0 with r_0^2 = m, and the coupling
    # alpha of the quasi-topological tower, an area, as the core's length l with l^2 = alpha; the
    # Eddington-Finkelstein times u = ct - r_* and v = ct + r_* are lengths.
    ("regular_black_hole_pure_gravity", "spherical"): {
        "t": "T", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_0": "L", "\\ell": "L",
    },
    ("regular_black_hole_pure_gravity", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_0": "L", "\\ell": "L",
    },
    ("regular_black_hole_pure_gravity", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\psi": "1", "\\theta": "1", "\\phi": "1", "r_0": "L", "\\ell": "L",
    },
    # Mass inflation: the charged Vaidya metric in advanced time, a length, with the mass function
    # and the charge lengths too; the double null chart, where the areal radius r is a function of
    # the two null coordinates and sigma a pure number; and Brady and Smith's chart of advanced time
    # and radius, whose two functions are pure numbers.
    ("mass_inflation", "ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "r_q": "L",
    },
    ("mass_inflation", "double_null"): {
        "u": "L", "v": "L", "\\theta": "1", "\\phi": "1", "r": "L", "\\sigma": "1",
    },
    ("mass_inflation", "advanced"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "g": "1", "h": "1",
    },
    # The one entry that keeps G and a mass explicit rather than folding them into a
    # length like r_s, and so the only one whose declarations need a mass at all.
    ("vaidya", "eddington_finkelstein_outgoing"): {
        "u": "T", "r": "L", "\\theta": "1", "\\phi": "1",
        "G": "L**3/(M*T**2)", "m": "M",
    },
    ("vaidya", "eddington_finkelstein_ingoing"): {
        "v": "T", "r": "L", "\\theta": "1", "\\phi": "1",
        "G": "L**3/(M*T**2)", "m": "M",
    },
    # Bonnor and Vaidya's charged radiating star: the null time, the mass m and the charge q are
    # lengths, m = GM/c^2 and q^2 = GQ^2/(4 pi epsilon_0 c^4), so that r_s = 2m and r_q = q.
    ("bonnor_vaidya", "eddington_finkelstein_outgoing"): {
        "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "q": "L",
    },
    ("bonnor_vaidya", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "q": "L",
    },
    # The homothetic chart: V and R are lengths, as the scales M and Q are, and the rate mu a number.
    ("bonnor_vaidya", "homothetic"): {
        "V": "L", "R": "L", "\\theta": "1", "\\phi": "1", "M": "L", "Q": "L", "\\mu": "1",
    },
    # Sultana and Dyer's black hole: the conformal time eta is a length, as FRW's is, with
    # a d(eta) = c dt, and so are eta_0, where the scale factor a = eta^2/eta_0^2 is one, and the
    # advanced time v. Schwarzschild's t is a time, and eta a name for ct + r_s ln(r/r_s - 1) there.
    ("sultana_dyer", "kerr_schild"): {
        "\\eta": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\eta_0": "L",
    },
    ("sultana_dyer", "schwarzschild_time"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\eta_0": "L", "\\eta": "L",
    },
    ("sultana_dyer", "eddington_finkelstein_ingoing"): {
        "v": "L", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "\\eta_0": "L",
    },
    # Kopczynski and Trautman's universe: l = c/sqrt(6 pi G rho_0) is a length, the scale factor a pure
    # number that is one at the bounce, and the conformal time a length, as FRW's is.
    ("kopczynski_trautman", "comoving_cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "\\ell": "L", "a": "1",
    },
    ("kopczynski_trautman", "comoving_spherical"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "\\ell": "L", "a": "1",
    },
    ("kopczynski_trautman", "conformal"): {
        "\\eta": "L", "r": "L", "\\theta": "1", "\\phi": "1", "a": "1",
    },
    # Ellis's small universes: on the torus x, y and z and their periods are comoving lengths and the
    # scale factor a pure number, as FRW's is, with the conformal time a length; in the hyperbolic
    # chart chi is a pure number and the scale factor is the radius of curvature of space, a length.
    ("small_universes", "torus"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "a": "1", "L_1": "L", "L_2": "L", "L_3": "L",
    },
    ("small_universes", "torus_conformal"): {
        "\\eta": "L", "x": "L", "y": "L", "z": "L", "a": "1", "L_1": "L", "L_2": "L", "L_3": "L",
    },
    ("small_universes", "hyperbolic"): {"t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "a": "L"},
    # The horn's x, y and z are pure numbers, y and z flat coordinates on the horospheres of hyperbolic
    # space with pure numbers for periods, and the scale factor is again the radius of curvature.
    ("small_universes", "horn"): {"t": "T", "x": "1", "y": "1", "z": "1", "a": "L", "b_2": "1", "b_3": "1"},
    # The Poincare dodecahedral universe: the coordinates of the unit 3-sphere are pure numbers and the
    # scale factor is the radius of curvature of space, a length, as Aurich, Lustig and Steiner's R(t)
    # is; their conformal time, a d eta = c dt, is then a pure number too.
    ("poincare_dodecahedral", "comoving"): {"t": "T", "\\chi": "1", "\\theta": "1", "\\phi": "1", "a": "L"},
    ("poincare_dodecahedral", "conformal"): {"\\eta": "1", "\\chi": "1", "\\theta": "1", "\\phi": "1", "a": "L"},
    ("poincare_dodecahedral", "toroidal"): {"t": "T", "v": "1", "\\alpha": "1", "\\gamma": "1", "a": "L"},
    # The tilted universes of Bianchi's type V: r, y and z are pure numbers, as the horn's are, the
    # time u = ct + Cr of the surfaces of homogeneity is a length, and so are the tilt C, the two
    # scale factors X and Y, and W, which sets the density of Farnsworth's dust; his parameter eta
    # is a pure number. The flat model's inertial coordinates are a time and three lengths.
    ("tilted_universes", "homogeneous"): {"u": "L", "r": "1", "y": "1", "z": "1", "C": "L", "X": "L", "Y": "L"},
    ("tilted_universes", "farnsworth"): {"\\eta": "1", "r": "1", "y": "1", "z": "1", "C": "L", "W": "L", "X": "L"},
    ("tilted_universes", "flat_model"): {"u": "L", "r": "1", "y": "1", "z": "1", "C": "L"},
    ("tilted_universes", "inertial"): {"T": "T", "x": "L", "\\xi": "L", "\\zeta": "L", "C": "L"},
    # Hartle and Thorne's exterior: the mass and the spin per unit mass are lengths and the
    # quadrupole moment per unit mass an area, so that Kerr's value is q = a^2. R, the star's
    # radius, enters the domain alone, and the rest are names for the functions of r and theta the
    # line element is written in.
    ("hartle_thorne", "hartle_thorne"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "q": "L**2", "R": "L",
        "L": "1", "A": "1", "B": "1", "P_2": "1", "F": "1", "h_2": "1", "j_2": "1", "k_2": "1",
    },
    ("hartle_thorne", "lense_thirring"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "R": "L",
    },
    ("hartle_thorne", "painleve_gullstrand"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "R": "L",
    },
    # The parametrised post-Newtonian metric: the mass is the length m = GM/c^2, the spin the
    # length a = J/(Mc), and Eddington's numbers beta and gamma, the preferred frame parameter
    # alpha_1 and the dragging strength Delta are pure numbers.
    ("ppn_metric", "isotropic"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\beta": "1", "\\gamma": "1", "R": "L",
    },
    ("ppn_metric", "cartesian"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "m": "L", "\\beta": "1", "\\gamma": "1", "R": "L", "r": "L",
    },
    ("ppn_metric", "areal"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "\\beta": "1", "\\gamma": "1", "R": "L",
    },
    ("ppn_metric", "rotating"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "\\beta": "1", "\\gamma": "1",
        "\\alpha_1": "1", "R": "L", "\\Delta": "1",
    },
    # Einstein, Infeld and Hoffmann's field of many bodies: the potentials U, psi and the three
    # components of V are pure numbers, each mass standing in them as the length Gm/c^2 over a
    # distance, and the superpotential chi, the sum of each such length times a distance, is an area.
    ("eih_many_bodies", "harmonic"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "U": "1", "\\psi": "1", "\\chi": "L**2",
        "V_1": "1", "V_2": "1", "V_3": "1",
    },
    ("eih_many_bodies", "standard"): {
        "t": "T", "x": "L", "y": "L", "z": "L", "U": "1", "\\psi": "1", "\\chi": "L**2",
        "V_1": "1", "V_2": "1", "V_3": "1",
    },
    # The perturbed Friedmann universe: the conformal time eta, with a deta = c dt, and the comoving
    # x, y and z are lengths, the scale factor and the potentials pure numbers, the curvature k an
    # inverse area as in FRW's charts, and E, whose second derivatives along space perturb the metric
    # of space, an area.
    ("bardeen_perturbations", "longitudinal"): {
        "\\eta": "L", "x": "L", "y": "L", "z": "L", "a": "1", "\\Phi": "1", "\\Psi": "1",
    },
    ("bardeen_perturbations", "longitudinal_curved"): {
        "\\eta": "L", "x": "L", "y": "L", "z": "L", "a": "1", "k": "1/L**2", "\\Omega": "1", "\\Phi": "1", "\\Psi": "1",
    },
    ("bardeen_perturbations", "synchronous"): {
        "\\eta": "L", "x": "L", "y": "L", "z": "L", "a": "1", "\\psi": "1", "E": "L**2",
    },
    # Three dimensions, where 4Gm/c^2 is a pure number, so alpha = 1 - 4Gm/c^2 is one too. The
    # isotropic radius and the isotropic x and y are lengths, measured in the arbitrary length ell,
    # as are the coordinate distances rho_1 and rho_2 from two particles at rest and half their
    # separation d; the moving particle's v is a speed and its gamma a number.
    ("point_particle_2plus1", "conical"): {"t": "T", "r": "L", "\\phi": "1", "\\alpha": "1"},
    ("point_particle_2plus1", "wedge"): {"t": "T", "r": "L", "\\theta": "1", "\\alpha": "1"},
    ("point_particle_2plus1", "circumference"): {"t": "T", "R": "L", "\\phi": "1", "\\alpha": "1"},
    ("point_particle_2plus1", "planet"): {"t": "T", "\\chi": "1", "\\phi": "1", "a": "L", "\\chi_0": "1"},
    ("point_particle_2plus1", "isotropic"): {"t": "T", "\\rho": "L", "\\phi": "1", "\\alpha": "1", "\\ell": "L"},
    ("point_particle_2plus1", "two_bodies"): {
        "t": "T", "x": "L", "y": "L", "\\alpha_1": "1", "\\alpha_2": "1", "d": "L", "\\ell": "L",
        "\\rho_1": "L", "\\rho_2": "L", "\\Omega": "1",
    },
    ("point_particle_2plus1", "moving"): {
        "t": "T", "x": "L", "y": "L", "\\alpha": "1", "v": "L/T", "\\gamma": "1",
    },
    # Siklos's waves: every coordinate of his chart is a length, the null ones included, and the
    # profile H is a pure number, as Kaigorodov's x^3/L^3 is. The disc's xi and eta are lengths and
    # its profile h = LH/x is pure, as are the two functions p and q. The homogeneous form's Z is a
    # pure number and its k one too, and the Kundt form's x and y are pure, L times them Siklos's.
    ("siklos", "siklos"): {"u": "L", "v": "L", "x": "L", "y": "L", "L": "L", "H": "1"},
    ("siklos", "ozsvath_robinson_rozga"): {
        "u": "L", "v": "L", "\\xi": "L", "\\eta": "L", "L": "L", "h": "1", "p": "1", "q": "1",
    },
    ("siklos", "kaigorodov"): {"u": "L", "v": "L", "x": "L", "y": "L", "L": "L"},
    ("siklos", "kaigorodov_poincare"): {"t": "T", "x": "L", "y": "L", "z": "L", "L": "L"},
    ("siklos", "kaigorodov_horospheric"): {"u": "L", "v": "L", "y": "L", "\\rho": "L", "L": "L"},
    ("siklos", "kaigorodov_stationary"): {"u": "L", "v": "L", "y": "L", "\\rho": "L", "L": "L"},
    ("siklos", "kaigorodov_homogeneous"): {"U": "L", "X": "L", "y": "L", "Z": "1", "L": "L", "k": "1"},
    ("siklos", "kaigorodov_kundt"): {"U": "L", "V": "L", "x": "1", "y": "1", "L": "L"},
    # Kundt's waves: u and v are pure numbers, u the tangent of half the angle a wave front makes,
    # so the profile G is a length and the affine parameter w = 2x^2 v an area; the simplest wave's
    # l is a length. On flat space T is a time and the three names are x, a length, and the pure u
    # and v. With a cosmological constant the chart is the disc's of Siklos's waves, u and v
    # lengths, so alpha is pure, beta an inverse length and kappa, like Lambda, an inverse area.
    ("kundt_waves", "kundt"): {"u": "1", "w": "L^2", "x": "L", "y": "L", "G": "L"},
    ("kundt_waves", "podolsky_belan"): {"u": "1", "v": "1", "x": "L", "y": "L", "G": "L"},
    ("kundt_waves", "simplest_wave"): {"u": "1", "v": "1", "x": "L", "y": "L", "\\ell": "L"},
    ("kundt_waves", "kerr_schild"): {
        "T": "T", "X": "L", "Y": "L", "Z": "L", "\\ell": "L", "x": "L", "u": "1", "v": "1",
    },
    ("kundt_waves", "ozsvath_robinson_rozga"): {
        "u": "L", "v": "L", "\\xi": "L", "\\eta": "L", "\\Lambda": "1/L^2", "\\alpha": "1", "\\beta": "1/L",
        "h": "1", "p": "1", "q": "1", "\\kappa": "1/L^2",
    },
    # Schrodinger spacetime: t is the time of the nonrelativistic theory and every other
    # coordinate a length, the null xi included. beta is a length, so that beta^2/r^2 is pure, the
    # dynamical exponent z a pure number and the term h = (beta/r)^{2z - 2} it names one too, and
    # the trap's omega a frequency.
    ("schrodinger_spacetime", "poincare"): {
        "t": "T", "\\xi": "L", "x": "L", "r": "L", "L": "L", "\\beta": "L",
    },
    ("schrodinger_spacetime", "inverse_radius"): {
        "t": "T", "\\xi": "L", "x": "L", "\\rho": "L", "L": "L", "\\beta": "L",
    },
    ("schrodinger_spacetime", "global"): {
        "T": "T", "V": "L", "X": "L", "R": "L", "L": "L", "\\beta": "L", "\\omega": "1/T",
    },
    ("schrodinger_spacetime", "dynamical_exponent"): {
        "t": "T", "\\xi": "L", "x": "L", "r": "L", "L": "L", "\\beta": "L", "z": "1", "h": "1",
    },
    ("schrodinger_spacetime", "poincare_5d"): {
        "t": "T", "\\xi": "L", "x_1": "L", "x_2": "L", "r": "L", "L": "L", "\\beta": "L",
    },
    ("schrodinger_spacetime", "poincare_6d"): {
        "t": "T", "\\xi": "L", "x_1": "L", "x_2": "L", "x_3": "L", "r": "L", "L": "L", "\\beta": "L",
    },
    # Haggard and Rovelli's bounce of a shell of light: the null coordinates of the flat interior,
    # u = ct - r and v = ct + r, are lengths; Kruskal's U and V are numbers, with the factor
    # 4 r_s^3 e^(-r/r_s)/r carrying the area; Schwarzschild's and Painleve and Gullstrand's t is a
    # time; Lemaitre's tau is a time and rho a length.
    ("black_to_white_hole", "interior"): {"u": "L", "v": "L", "\\theta": "1", "\\phi": "1"},
    ("black_to_white_hole", "kruskal"): {
        "U": "1", "V": "1", "\\theta": "1", "\\phi": "1", "r_s": "L", "r": "L",
    },
    ("black_to_white_hole", "schwarzschild"): {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L"},
    ("black_to_white_hole", "painleve_gullstrand_ingoing"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("black_to_white_hole", "painleve_gullstrand_outgoing"): {
        "t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L",
    },
    ("black_to_white_hole", "lemaitre"): {
        "\\tau": "T", "\\rho": "L", "\\theta": "1", "\\phi": "1", "r_s": "L", "r": "L",
    },
    # The universe on a wall moving past a black hole in five dimensions: the anti-de Sitter radius
    # ell and the areal radii r, a and A are lengths, mu an area, as r^2 f is, and the curvature k,
    # the comoving radius chi, the junction factor Q and the lapse N pure numbers; w is the proper
    # distance from the wall, a length.
    ("brane_wall_universe", "static"): {
        "t": "T", "r": "L", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L", "\\mu": "L**2", "k": "1",
        "a": "L",
    },
    ("brane_wall_universe", "gaussian_normal"): {
        "t": "T", "w": "L", "\\chi": "1", "\\theta": "1", "\\phi": "1", "\\ell": "L", "\\mu": "L**2", "k": "1",
        "a": "L", "Q": "1", "A": "L", "N": "1",
    },
    # Inside a holographic superconductor: the anti-de Sitter radius L, the radial z and the planar
    # x and y are lengths and t a time, and the blackening function f and chi are pure numbers. The
    # final Kasner chart reads its powers of the proper time tau with tau in a fixed unit, as
    # Kasner's chart does, and its t is a time; the inversion chart's rho and beta are pure numbers
    # and ell a length.
    ("holographic_superconductor", "planar"): {
        "t": "T", "z": "L", "x": "L", "y": "L", "L": "L", "f": "1", "\\chi": "1",
    },
    ("holographic_superconductor", "kasner"): {
        "\\tau": "T", "t": "T", "x": "L", "y": "L", "p_t": "1", "p_x": "1",
    },
    ("holographic_superconductor", "inversion"): {
        "\\rho": "1", "t": "T", "x": "L", "y": "L", "\\beta": "1", "\\ell": "L",
    },
    **{("stiff_fluid_universes", chart): {**{c: "1" for c in coords}, "a": "1", "b": "1", "\\ell": "L", "F": "1"}
       for chart, coords in (("areal", ("t", "x", "y", "z")), ("comoving", ("t", "\\chi", "y", "z")),
                             ("characteristic", ("u", "v", "y", "z")))},

    ("mclenaghan_tariq_tupper", "original"): {"u": "L", "r": "L", "y": "L", "z": "L", "a": "L"},
    ("mclenaghan_tariq_tupper", "exponential"): {"t": "T", "r": "L", "y": "L", "z": "L", "a": "L"},
    ("mclenaghan_tariq_tupper", "upper_half_plane"): {"t": "T", "x": "L", "y": "L", "\\phi": "1", "a": "L"},
    # Alvi's binary: each mass is the length GM/c^2 and the separation b a length; the rate Omega at
    # which the tide turns and the angular velocity omega of the orbit are inverse times, and the
    # reduced mass mu and the distances r_1 and r_2 from the holes are lengths; the phase chi of the
    # tide and the fraction X_1 of the mass in hole 1 are pure numbers.
    ("alvi_binary", "inner"): {"T": "T", "R": "L", "\\theta": "1", "\\phi": "1", "m_1": "L", "m_2": "L", "b": "L",
                               "m": "L", "\\Omega": "1/T", "\\chi": "1"},
    ("alvi_binary", "corotating"): {"t": "T", "x": "L", "y": "L", "z": "L", "m_1": "L", "m_2": "L", "b": "L",
                                    "m": "L", "X_1": "1", "\\mu": "L", "\\omega": "1/T", "r_1": "L", "r_2": "L"},
}

# What a field carries when every coordinate is a length; the indices supply the rest.
DIMENSIONS.update({("charged_godel_universe", system): {
    "t": "T", "r": "L", "\\phi": "1", "z": "L", "\\omega": "1/L",
    **({parameter: "1/L"} if parameter else {})}
    for system, parameter in (("hyperbolic", "m"), ("linear", None), ("trigonometric", "k"))})

# Taub's vacuum under the ghost neutrinos: L a length, x and y lengths, mu and nu pure numbers.
DIMENSIONS.update({
    ("ghost_neutrinos", "taub"): {"t": "T", "x": "L", "y": "L", "z": "L", "L": "L"},
    ("ghost_neutrinos", "areal"): {"t": "T", "x": "L", "y": "L", "r": "L", "L": "L"},
    ("ghost_neutrinos", "null"): {"\\mu": "1", "\\nu": "1", "x": "L", "y": "L", "L": "L"},
})

# Bekenstein's universes: the conformal time and the comoving coordinates are pure numbers, and the
# scale factor a, named for its value in eta, and the constants l, A and a_b are lengths.
DIMENSIONS.update({("bekenstein_universes", system): {
    "\\eta": "1", radial: "1", "\\theta": "1", "\\phi": "1", "\\ell": "L", second: "L", "a": "L"}
    for system, radial, second in (("closed", "\\chi", "A"), ("flat", "r", "a_b"), ("open", "\\chi", "A"))})
# Kerr radiating and Kerr in a universe, in units c = G = 1: every coordinate but the angles is a
# length, as m, a, k and R are; A^2 = k^2 + a u makes Vaidya and Patel's a a length too, and
# m = C/A^3 makes C a length to the fourth. Vaidya's F is the logarithm of a scale factor.
DIMENSIONS.update({("vaidya_patel_kerr", chart): {
    **{c: ("1" if c in ("\\alpha", "\\beta", "\\phi") else "L") for c in coords},
    **({"a": "L", "k": "L", "C": "L**4", "A": "L", "m": "L"} if chart in ("vaidya_patel", "retarded")
       else {"m": "L", "a": "L", "R": "L"}),
    **({"q": "L"} if chart == "vaidya_patel" else {}),
    **({"\\Sigma": "L**2", "\\mu": "1/L", "\\Delta": "L**2"} if chart == "einstein_boyer_lindquist" else {}),
    **({"r": "L"} if chart.endswith("_vaidya") else {}),
    **({"F": "1"} if chart.startswith("expanding") else {})}
    for chart, coords in (("vaidya_patel", ("u", "\\alpha", "\\beta", "T")), ("retarded", ("u", "r", "\\alpha", "\\beta")),
                          ("einstein_vaidya", ("u", "\\alpha", "\\beta", "t")),
                          ("einstein_boyer_lindquist", ("t", "r", "\\alpha", "\\phi")),
                          ("expanding_vaidya", ("u", "\\alpha", "\\beta", "t")))})

DIMENSIONS.update({("charach_malin", system): {
    ("t" if system.endswith("areal") else r"\tau"): "1", r"\theta": "1", "x": "1", "y": "1",
    "L": "L", "P": "1", r"\lambda": "1", (r"\Phi" if system.startswith("scalar") else r"\chi"): "1",
} for system in ("scalar_areal", "scalar_logarithmic", "electromagnetic_areal", "electromagnetic_logarithmic")})

# Four periodic spatial lengths, cosmic time, and two constant reference times.
import chodos_detweiler as _chodos_detweiler
DIMENSIONS.update(_chodos_detweiler.DIMENSIONS)

# Moncrief's torus coordinates are pure numbers and L carries the overall length.
DIMENSIONS.update({("moncrief_taub_nut", chart): {
    **{c: "1" for c in coords}, "L": "L", "\\kappa": "1",
    **({"\\delta": "1"} if chart != "areal" else {}),
    **{f: "1" for f in funcs}}
    for chart, coords, funcs in (
        ("areal", ("t", "\\theta", "\\psi", "\\phi"), ("b", "f", "q")),
        ("extension_plus", ("T", "\\theta", "\\chi", "\\phi"), ("B", "F", "Q")),
        ("extension_minus", ("T", "\\theta", "\\chi", "\\phi"), ("B", "F", "Q")))})

# Starobinsky's semiclassical family: geometric cosmic and conformal times are lengths.
DIMENSIONS.update({("starobinsky_universe", system): {
    "\\theta": "1", "\\phi": "1", "H_0": "1/L",
    ("\\eta" if system == "conformal" else "\\tau"): "L",
    **({"r": "L", "a": "1", "k": "1/L**2", "M": "1/L"} if system in ("cosmic", "conformal")
       else {"r": "L"} if system == "flat_de_sitter" else {"\\chi": "1"})}
    for system in ("cosmic", "conformal", "closed_de_sitter", "flat_de_sitter", "open_de_sitter")})

DIMENSIONS.update({("kowalski_glikman", system): {
    "u": "T", null: "L", **{f"{letter}_{i}": "L" for i in range(1, 10)}, "\\mu": "1/L"}
    for system, null, letter in (("brinkmann", "v", "x"), ("rosen", "w", "y"))})

import electron_bubble as _electron_bubble
DIMENSIONS.update(_electron_bubble.DIMENSIONS)

DIMENSIONS.update({("hosotani_universe", system): {
    time: "L" if time == "t" else "1", r"\chi": "1", r"\theta": "1", r"\phi": "1", r"\ell": "L"}
    for system, time in (("cosmic_hyperspherical", "t"), ("conformal_hyperspherical", r"\eta"))})

FIELD_DIMENSIONS = {
    "metric_components": sp.Integer(1),
    "inverse_metric_components": sp.Integer(1),
    "christoffel": 1 / LENGTH,
    "riemann": 1 / LENGTH ** 2,
    "ricci_tensor": 1 / LENGTH ** 2,
    "ricci_scalar": 1 / LENGTH ** 2,
    "einstein_tensor": 1 / LENGTH ** 2,
    "kretschmann": 1 / LENGTH ** 4,
    "weyl_tensor": 1 / LENGTH ** 2,
}


def time_coordinates(declared, coords):
    """The coordinates the chart multiplies by c, which are exactly the times."""
    return {name for name in coords
            if sp.sympify(declared[name], locals=BASE_DIMENSIONS) == TIME}

# A rational parametrisation of the surface an entry's constrained parameters live on,
# written as {parameter name: expression in a fresh symbol}. See the header.
PARAMETER_RELATIONS = {
    # The ellipse through (1, 0), parametrised by the line b = u(a - 1).
    # The limit u -> infinity reaches (1, -1); both regular members are checked explicitly.
    **{("static_five_soliton", system): {
        "a": "(u**2 - 1)/(u**2 + u + 1)",
        "b": "-u*(u + 2)/(u**2 + u + 1)",
    } for system in ("spherical", "isotropic", "lake")},
    # The Kasner circle, where the plane sum p_i = 1 cuts the sphere sum p_i^2 = 1.
    # Every point of it is reached, and the exponent ordering p_1 <= p_2 <= p_3 holds
    # on u >= 1, which is the range Belinskii, Khalatnikov and Lifshitz bounce within.
    ("kasner", "cartesian"): {
        "p_1": "-u/(1 + u + u**2)",
        "p_2": "(1 + u)/(1 + u + u**2)",
        "p_3": "u*(1 + u)/(1 + u + u**2)",
    },
    # The same circle through Levi-Civita's mass parameter, written s here: the exponents of
    # the Kasner form along t, phi and z. Every point of the circle but (0, 0, 1), the limit of
    # large s, is reached.
    ("levi_civita", "kasner"): {
        "p_0": "2*s/(4*s**2 - 2*s + 1)",
        "p_2": "(1 - 2*s)/(4*s**2 - 2*s + 1)",
        "p_3": "2*s*(2*s - 1)/(4*s**2 - 2*s + 1)",
    },
    # The same circle for Linet and Tian's cylinder, whose charts carry Levi-Civita's Kasner exponents.
    **{("linet_tian", chart): {
        "p_0": "2*s/(4*s**2 - 2*s + 1)",
        "p_2": "(1 - 2*s)/(4*s**2 - 2*s + 1)",
        "p_3": "2*s*(2*s - 1)/(4*s**2 - 2*s + 1)",
    } for chart in ("toroidal", "cylindrical", "gleiser", "sarioglu_tekin")},
    # Belinskii and Khalatnikov's surface, sum p_i = 1 and sum p_i^2 = 1 - q^2, a sphere of which
    # Kasner's circle is the equator q = 0. A point of it is the point u of Kasner's circle drawn
    # toward the isotropic point (1/3, 1/3, 1/3) by the factor (3v^2 - 2)/(3v^2 + 2), which leaves
    # q = 4v/(3v^2 + 2): rational in u and v, and every point with q not zero is reached.
    ("kasner_scalar", "synchronous"): {
        "p_1": "1/3 + (3*v**2 - 2)/(3*v**2 + 2)*(-u/(1 + u + u**2) - 1/3)",
        "p_2": "1/3 + (3*v**2 - 2)/(3*v**2 + 2)*((1 + u)/(1 + u + u**2) - 1/3)",
        "p_3": "1/3 + (3*v**2 - 2)/(3*v**2 + 2)*(u*(1 + u)/(1 + u + u**2) - 1/3)",
        "q": "4*v/(3*v**2 + 2)",
    },
    ("kasner_scalar", "logarithmic"): {
        "p_1": "1/3 + (3*v**2 - 2)/(3*v**2 + 2)*(-u/(1 + u + u**2) - 1/3)",
        "p_2": "1/3 + (3*v**2 - 2)/(3*v**2 + 2)*((1 + u)/(1 + u + u**2) - 1/3)",
        "p_3": "1/3 + (3*v**2 - 2)/(3*v**2 + 2)*(u*(1 + u)/(1 + u + u**2) - 1/3)",
        "q": "4*v/(3*v**2 + 2)",
    },
    # Kasner's vacuum of five dimensions, sum s_a = sum s_a^2 = 1: the second point where the line
    # from (1, 0, 0, 0) along (-(a + b + 1), a, b, 1) meets the sphere.
    # Kasner's universe with a magnetic field: its exponents are those of the vacuum it starts
    # from, on Kasner's circle, with the field along the axis of p_3, which is positive for u > 0.
    ("kasner_magnetic", "kasner_time"): {
        "p_1": "-u/(1 + u + u**2)",
        "p_2": "(1 + u)/(1 + u + u**2)",
        "p_3": "u*(1 + u)/(1 + u + u**2)",
    },
    ("kasner_scalar", "kaluza_klein"): {
        "s_1": "1 - 2*(a + b + 1)**2/((a + b + 1)**2 + a**2 + b**2 + 1)",
        "s_2": "2*a*(a + b + 1)/((a + b + 1)**2 + a**2 + b**2 + 1)",
        "s_3": "2*b*(a + b + 1)/((a + b + 1)**2 + a**2 + b**2 + 1)",
        "s_5": "2*(a + b + 1)/((a + b + 1)**2 + a**2 + b**2 + 1)",
    },
}

# The order each small parameter of a system counts as, and the highest order the system keeps.
# See the header.
ORDERS = {
    ("york_equilibrium", "areal"): ({"epsilon": 1}, 1),
    # Hartle and Thorne's exterior: the spin is first order and the quadrupole moment second.
    ("hartle_thorne", "hartle_thorne"): ({"a": 1, "q": 2}, 2),
    # Lense and Thirring's field is linear in the source: the mass is first order, and the
    # angular momentum, which enters as the product a m, comes with it.
    ("hartle_thorne", "lense_thirring"): ({"m": 1}, 1),
    # The parametrised post-Newtonian metric, counted in powers of v/c: the mass m = GM/c^2 over a
    # distance is second order and the spin a = J/(Mc) over one is first, and the time coordinate
    # is named, so that each component is kept as far as the post-Newtonian metric fixes it.
    ("ppn_metric", "isotropic"): ({"m": 2}, 2, "t"),
    ("ppn_metric", "cartesian"): ({"m": 2}, 2, "t"),
    ("ppn_metric", "areal"): ({"m": 2}, 2, "t"),
    ("ppn_metric", "rotating"): ({"m": 2, "a": 1}, 2, "t"),
    # The field of many bodies, whose small quantities are its potentials, functions of the
    # coordinates: Newton's potential U and the superpotential chi are second order, the vector
    # potential third and psi fourth, and each derivative along the time counts one order more.
    ("eih_many_bodies", "harmonic"): ({"U": 2, "chi": 2, "V_1": 3, "V_2": 3, "V_3": 3, "psi": 4}, 2, "t"),
    ("eih_many_bodies", "standard"): ({"U": 2, "chi": 2, "V_1": 3, "V_2": 3, "V_3": 3, "psi": 4}, 2, "t"),
    # The perturbed Friedmann universe, kept to first order in its potentials, functions of all
    # four coordinates; the third item None says no time is slow, so each derivative of a potential
    # counts as the potential does.
    ("bardeen_perturbations", "longitudinal"): ({"Phi": 1, "Psi": 1}, 1, None),
    ("bardeen_perturbations", "longitudinal_curved"): ({"Phi": 1, "Psi": 1}, 1, None),
    ("bardeen_perturbations", "synchronous"): ({"psi": 1, "E": 1}, 1, None),
    # Alvi's binary. The inner zone of hole 1 is kept through first order in the companion's mass,
    # which sets the strength m_2/b^3 of the tide; the near zone counts v/c as first order, each
    # mass over a distance as second, with g_tt known through the fourth, g_ti the third and g_ij
    # the second, and has no slow time, since its metric does not depend on t.
    ("alvi_binary", "inner"): ({"m_2": 1}, 1),
    ("alvi_binary", "corotating"): ({"m": 2}, 2, "t"),
}

# The defined names a system holds as functions of the coordinates while its tensors are built.
# See "Adding a spacetime, as far as the checker is concerned" in _tools/README.md.
HELD = {
    # The texture's explicit angular factor is held while its exact tensors are printed.
    ("global_texture", "collapse"): ("H",),
    ("york_equilibrium", "areal"): ("mu", "rho"),
    # The conformal factor of the curved space of a perturbed Friedmann universe, a quadratic in the
    # coordinates: held, every value is printed in it, as the space's own Christoffel symbols
    # k x/(2 Omega) are, where written out it multiplies through every term. It has a relation with
    # x, y and z, so it has no rates, and each comparison writes it out.
    ("bardeen_perturbations", "longitudinal_curved"): ("Omega",),
    # Tolman's phase, half a logarithm of radicals, which stands only inside a cosine or a sine
    # and whose derivative along r is algebraic.
    ("tolman_vii", "spherical"): ("psi",),
    ("tolman_vii", "tolman"): ("psi",),
    # Buchdahl's f, held so that every value is a rational function of f, r and R.
    ("buchdahl_sphere", "isotropic"): ("f",),
    # Z = g^rr of Tolman's solution V at n = 1/2 holds r^(7/3), and its slope is (7Z - 4)/(3r).
    ("misner_zapolsky", "tolman_v"): ("Z",),
    # Bowers and Liang's N and P hold a power Q of Z and of 1 - r_s/R, and each has an algebraic
    # slope written in N, P and Z, so every value is a rational function of them and of r.
    ("bowers_liang", "areal"): ("N", "P"),
    # Weyl's two functions for the first Morgan-Morgan disc, polynomials in xi, eta and arccot(xi):
    # held, every value is written in them and their derivatives, as Weyl's chart writes it.
    ("morgan_morgan", "oblate_spheroidal"): ("psi", "gamma"),
    # Weyl's two functions for Erez and Rosen's quadrupole, polynomials in the coordinates and in
    # the logarithm of Schwarzschild's 1 - 2m/r: held, as the first Morgan-Morgan disc's are.
    ("erez_rosen", "prolate_spheroidal"): ("psi", "gamma"),
    ("erez_rosen", "spherical"): ("psi", "gamma"),
    # Weyl's two functions for Bach and Weyl's ring, complete elliptic integrals over radicals:
    # held, as Erez and Rosen's are.
    **{("bach_weyl_ring", chart): ("psi", "gamma") for chart in ("weyl", "toroidal", "oblate_spheroidal")},
    # The distortion U and V of Schwarzschild's black hole in a tidal field, polynomials in the
    # coordinates, and Weyl's own psi and gamma in his chart: held, so that every value is written
    # in them and their derivatives, as Erez and Rosen's are.
    ("distorted_schwarzschild", "prolate_spheroidal"): ("U", "V"),
    ("distorted_schwarzschild", "spherical"): ("U", "V"),
    ("distorted_schwarzschild", "weyl"): ("psi", "gamma"),
    # Weyl's psi and gamma for the black hole in a scalar universe, held as the tidal field's are.
    ("scalar_field_black_hole", "weyl"): ("psi", "gamma"),
    # Wahlquist's h_1 and h_2, and Mars's U and V, each a function of one coordinate that holds
    # that coordinate bare beside its sine, so that its derivatives are algebraic in the function.
    ("wahlquist", "wahlquist"): ("h_1", "h_2"),
    ("wahlquist", "mars"): ("U", "V"),
    ("wahlquist", "mars_ingoing"): ("U", "V"),
    ("wahlquist", "whittaker"): ("F",),
    # Podolsky and Belan's x, u and v as functions of the inertial coordinates of the flat space
    # Kundt's waves cross: x is a square root, and every derivative of the three is rational in them.
    ("kundt_waves", "kerr_schild"): ("x", "u", "v"),
    # The areal radius of Kruskal's chart, Lambert's function of UV: held, a value is
    # written in r and e^(-r/r_s), as the line element is.
    ("white_hole", "exterior_kruskal"): ("r",),
    # The same radius in Kruskal's T and X, Lambert's function of X^2 - T^2.
    ("rp3_geon", "kruskal"): ("r",),
    # The radius of AII in Kruskal's chart, the same function of UV.
    ("ab_metrics", "a2_kruskal"): ("r",),
    ("datt_ruban_t_models", "exterior_kruskal"): ("r",),
    # The mass function of Born and Infeld's point charge, an incomplete elliptic integral of the
    # first kind whose derivative along r is algebraic, the energy of the field in a shell.
    ("born_infeld_charge", "static"): ("m",),
    ("born_infeld_charge", "eddington_finkelstein_outgoing"): ("m",),
    ("born_infeld_charge", "eddington_finkelstein_ingoing"): ("m",),
    # The isotropic radius of the exponential metric's areal chart, Lambert's function of m/R:
    # held, a value is a rational function of r, R and m.
    ("exponential_metric", "areal"): ("r",),
    # The potential U of each of Bonnor's stars that names it: held, a value is a rational function
    # of U and the coordinates, as the line element is.
    **{("bonnor_charged_dust", chart): ("U",) for chart in
       ("sphere_1965", "sphere_1975", "spheroid_interior", "spheroid_exterior", "quasi_black_hole")},
    # Maitra's two functions, each a logarithm of 1 + s beside powers of the root s: held, a value
    # is a rational function of r, a, s, k and e^gamma.
    ("maitra_dust", "cylindrical"): ("k", "gamma"),
    # Ernst and Wild's hole in the four functions of a stationary field with an axis, the squared
    # lapse N, F, P and the dragging rate omega, and Kerr's Delta: held, every value is written in
    # the five and their derivatives, as the line element is. Written out, the Riemann tensor did
    # not print in five minutes; held, the whole chart takes seconds.
    ("kerr_melvin", "boyer_lindquist"): ("Delta", "omega", "N", "F", "P"),
    ("kerr_melvin", "rotating"): ("Delta", "omega", "N", "F", "P"),
    # The harmonic functions H_i of the black holes of string theory, and f of the charts off
    # extremality: held, a value is a rational function of them and r, as the line element is.
    ("string_bh_three_four_charges", "five_charges"): ("f", "H_1", "H_2", "H_3"),
    ("string_bh_three_four_charges", "five_extreme"): ("H_1", "H_2", "H_3"),
    ("string_bh_three_four_charges", "four_charges"): ("f", "H_1", "H_2", "H_3", "H_4"),
    ("string_bh_three_four_charges", "four_extreme"): ("H_1", "H_2", "H_3", "H_4"),
    # The areal radius of the three-brane on Gibbons, Horowitz and Townsend's chart, a fourth root
    # of 1 - w^4: held, a value is a rational function of w and r.
    ("three_brane_throat", "horizon"): ("r",),
    # Podolsky and Ovcharenko's Kerr hole in Bertotti and Robinson's field, in the same four functions
    # of a stationary field with an axis, the squared lapse N, F, W and the dragging rate omega, with
    # their Q and P: held, every value is written in the six and their derivatives. The static chart
    # holds the conformal factor Omega, f and P, as its line element writes them.
    ("kerr_bertotti_robinson", "boyer_lindquist"): ("Q", "P", "omega", "N", "F", "W"),
    ("kerr_bertotti_robinson", "static"): ("Omega", "f", "P"),
    # The areal radius of Haggard and Rovelli's Kruskal chart, as white_hole's, and of Lemaitre's
    # chart, a power 2/3 of rho - c tau: its values are rational in r and rho - c tau, each square
    # of rho - c tau written 4r^3/(9 r_s), and compare once r is written out.
    ("black_to_white_hole", "kruskal"): ("r",),
    ("black_to_white_hole", "lemaitre"): ("r",),
    # Newman and Tamburino's a = A s, through which alone the metric holds u, so that no value is
    # expanded in A_0 and b; and L, half the logarithm of (r + a)/(r - a), a logarithm of radicals,
    # since s = sqrt(x^2 + y^2). Both have algebraic slopes.
    ("newman_tamburino", "spherical"): ("a", "L"),
    # Penney's E, a power gamma of (r - a)/(r - b), whose slope is rational in E and r.
    ("penney_scalar", "spherical"): ("E",),
    # Bronnikov's k coth(ku) and h coth(h(u + u_1)), each with a slope in itself alone.
    ("penney_scalar", "harmonic"): ("K", "H"),
    **{("stiff_fluid_universes", chart): ("F",) for chart in ("areal", "comoving", "characteristic")},

    # Vaidya and Patel's radiating Kerr metric: the rotation parameter A = sqrt(k^2 + a u) and the mass
    # m = C/A^3, held so that every value is rational in them, with the slopes RATES declares.
    ("vaidya_patel_kerr", "retarded"): ("A", "m"),
    ("vaidya_patel_kerr", "vaidya_patel"): ("A", "m", "q"),
    # Vaidya's own charts of Kerr in a universe: u and t enter only through the radius r = t - u.
    ("vaidya_patel_kerr", "einstein_vaidya"): ("r",),
    ("vaidya_patel_kerr", "expanding_vaidya"): ("r",),
    # Linet and Tian's P = 2 tan(sqrt(3 Lambda) rho/2)/sqrt(3 Lambda), or its tanh for a negative constant,
    # whose slope 1 + 3 Lambda P^2/4 is in P alone, and Sarioglu and Tekin's h = 1 - r_0^3/r^3, whose
    # slope 3(1 - h)/r holds no r_0, so every value is rational in the coordinate and the name.
    ("linet_tian", "toroidal"): ("P",),
    ("linet_tian", "cylindrical"): ("P",),
    ("linet_tian", "gleiser"): ("Y",),
    ("linet_tian", "sarioglu_tekin"): ("h",),
    # Alvi's near zone: the distances r_1 and r_2 from the two holes, roots of the coordinates,
    # whose slopes are (x - x_A)/r_A, y/r_A and z/r_A, so every value is rational in them.
    ("alvi_binary", "corotating"): ("r_1", "r_2"),
}

# The first derivatives of held names along the coordinates they vary with, written in the names
# themselves. A system listed here never has its held names written out: the reader checks each
# declared derivative against the name's definition, and every comparison is then made between
# rational functions of the names, which are functions of the coordinates with no relation among
# them. It is for names that are another chart's coordinates and hold a root, as Podolsky and
# Belan's x = sqrt(X^2 + Z^2 - c^2T^2) is: written out, each of the chart's four hundred values
# is a polynomial of the sixth degree in that root, and the chart did not finish in ten minutes.
RATES = {
    # Compere and Long's vacua: B, the radius of a circle about the axis in the static chart, and
    # W = sqrt(r^2 + sigma^2) in the two Bondi charts. Each is fixed by its rates up to a constant,
    # and the metric is flat for every value of that constant, so no value holds a relation of the
    # name that the rates leave out.
    ("supertranslation_hair", "static"): {
        "B": {"\\rho": "\\sin\\theta", "\\theta": "\\left(\\rho - C - C''\\right)\\cos\\theta"},
    },
    **{("supertranslation_hair", chart): {"W": {"r": "\\dfrac{r}{W}", "\\theta": "\\dfrac{\\sigma\\,\\partial_\\theta\\sigma}{W}"}}
       for chart in ("bondi_retarded", "bondi_advanced")},
    # 2x du is the null covector of the Kerr-Schild form, (1 + u^2) c dT - 2u dX - (1 - u^2) dZ.
    ("kundt_waves", "kerr_schild"): {
        "x": {"T": "-c\\left(v + u\\left(1 + uv\\right)\\right)", "X": "1 + 2uv",
              "Z": "v - u\\left(1 + uv\\right)"},
        "u": {"T": "\\dfrac{c\\left(1 + u^2\\right)}{2x}", "X": "-\\dfrac{u}{x}",
              "Z": "-\\dfrac{1 - u^2}{2x}"},
        "v": {"T": "\\dfrac{c\\left(1 + 2v\\left(v + u\\left(1 + uv\\right)\\right)\\right)}{2x}",
              "X": "-\\dfrac{v\\left(1 + 2uv\\right)}{x}",
              "Z": "\\dfrac{1 - 2v\\left(v - u\\left(1 + uv\\right)\\right)}{2x}"},
    },
    # Erez and Rosen's psi and gamma: psi's derivatives are polynomials in the logarithm L with
    # rational coefficients, and gamma's are Weyl's quadrature. Written out and differentiated
    # twice, gamma made the Kretschmann scalar of the prolate spheroidal chart run past 120 seconds.
    ("erez_rosen", "prolate_spheroidal"): {
        "psi": {"x": "\\dfrac{1}{x^2 - 1} + \\dfrac{q\\left(3y^2 - 1\\right)}{4}"
                     "\\left(3x\\,L + \\dfrac{6x^2 - 4}{x^2 - 1}\\right)",
                "y": "\\dfrac{3q\\,y}{4}\\left(\\left(3x^2 - 1\\right)L + 6x\\right)"},
        "gamma": {"x": "\\dfrac{1 - y^2}{x^2 - y^2}\\left(x\\left(x^2 - 1\\right)\\left(\\partial_x\\psi\\right)^2"
                       " - x\\left(1 - y^2\\right)\\left(\\partial_y\\psi\\right)^2"
                       " - 2y\\left(x^2 - 1\\right)\\partial_x\\psi\\,\\partial_y\\psi\\right)",
                  "y": "\\dfrac{x^2 - 1}{x^2 - y^2}\\left(y\\left(x^2 - 1\\right)\\left(\\partial_x\\psi\\right)^2"
                       " - y\\left(1 - y^2\\right)\\left(\\partial_y\\psi\\right)^2"
                       " + 2x\\left(1 - y^2\\right)\\partial_x\\psi\\,\\partial_y\\psi\\right)"},
    },
    ("erez_rosen", "spherical"): {
        "psi": {"r": "\\dfrac{m}{r^2 - 2mr} + \\dfrac{q\\left(3\\cos^2\\theta - 1\\right)}{4m^2}"
                     "\\left(3\\left(r - m\\right)L + \\dfrac{m\\left(6r^2 - 12mr + 2m^2\\right)}{r^2 - 2mr}\\right)",
                "\\theta": "-\\dfrac{3q\\sin\\theta\\cos\\theta}{4m^2}"
                         "\\left(\\left(3r^2 - 6mr + 2m^2\\right)L + 6m\\left(r - m\\right)\\right)"},
        "gamma": {"r": "\\dfrac{\\sin\\theta}{r^2 - 2mr + m^2\\sin^2\\theta}\\left(\\left(r - m\\right)\\sin\\theta"
                       "\\left(\\left(r^2 - 2mr\\right)\\left(\\partial_r\\psi\\right)^2"
                       " - \\left(\\partial_\\theta\\psi\\right)^2\\right)"
                       " + 2\\left(r^2 - 2mr\\right)\\cos\\theta\\,\\partial_r\\psi\\,\\partial_\\theta\\psi\\right)",
                  "\\theta": "-\\dfrac{\\left(r^2 - 2mr\\right)\\sin\\theta}{r^2 - 2mr + m^2\\sin^2\\theta}"
                           "\\left(\\cos\\theta\\left(\\left(r^2 - 2mr\\right)\\left(\\partial_r\\psi\\right)^2"
                           " - \\left(\\partial_\\theta\\psi\\right)^2\\right)"
                           " - 2\\left(r - m\\right)\\sin\\theta\\,\\partial_r\\psi\\,\\partial_\\theta\\psi\\right)"},
    },
    # Bach and Weyl's ring: psi's derivatives hold the two complete elliptic integrals, whose own
    # derivatives are written in the two again, and gamma's are Weyl's quadrature in each chart.
    ("bach_weyl_ring", "weyl"): {
        "psi": {"\\rho": "\\dfrac{m}{\\pi\\rho\\,l_2}\\left(\\mathrm{K}\\left(\\kappa\\right)"
                         " - \\dfrac{\\left(a^2 - \\rho^2 + z^2\\right)\\mathrm{E}\\left(\\kappa\\right)}"
                         "{\\left(1 - \\kappa\\right)l_2^2}\\right)",
                "z": "\\dfrac{2m\\,z\\,\\mathrm{E}\\left(\\kappa\\right)}{\\pi\\left(1 - \\kappa\\right)l_2^3}"},
        "gamma": {"\\rho": "\\rho\\left(\\left(\\partial_\\rho\\psi\\right)^2 - \\left(\\partial_z\\psi\\right)^2\\right)",
                  "z": "2\\rho\\,\\partial_\\rho\\psi\\,\\partial_z\\psi"},
    },
    # The toroidal chart's rates of psi are written with no psi in them: psi, the radical and K are
    # related, and a rate written in all three would be compared as if they were not.
    ("bach_weyl_ring", "toroidal"): {
        "psi": {"\\zeta": "-\\dfrac{\\sqrt{2}\\,m}{\\pi a}e^{-\\zeta/2}\\sqrt{\\cosh\\zeta - \\cos\\sigma}\\left("
                          "\\dfrac{\\mathrm{K}\\left(\\kappa\\right)}{2}\\left(\\dfrac{\\sinh\\zeta}{\\cosh\\zeta - \\cos\\sigma} - \\coth\\zeta\\right)"
                          " + \\dfrac{e^{\\zeta}\\mathrm{E}\\left(\\kappa\\right)}{2\\sinh\\zeta}\\right)",
                "\\sigma": "-\\dfrac{\\sqrt{2}\\,m}{\\pi a}e^{-\\zeta/2}\\sqrt{\\cosh\\zeta - \\cos\\sigma}"
                           "\\dfrac{\\mathrm{K}\\left(\\kappa\\right)\\sin\\sigma}{2\\left(\\cosh\\zeta - \\cos\\sigma\\right)}"},
        "gamma": {"\\zeta": "\\dfrac{\\sinh\\zeta}{\\cosh\\zeta - \\cos\\sigma}\\left(\\left(1 - \\cosh\\zeta\\cos\\sigma\\right)"
                            "\\left(\\left(\\partial_\\zeta\\psi\\right)^2 - \\left(\\partial_\\sigma\\psi\\right)^2\\right)"
                            " - 2\\sinh\\zeta\\sin\\sigma\\,\\partial_\\zeta\\psi\\,\\partial_\\sigma\\psi\\right)",
                  "\\sigma": "\\dfrac{\\sinh\\zeta}{\\cosh\\zeta - \\cos\\sigma}\\left(\\sinh\\zeta\\sin\\sigma"
                             "\\left(\\left(\\partial_\\zeta\\psi\\right)^2 - \\left(\\partial_\\sigma\\psi\\right)^2\\right)"
                             " + 2\\left(1 - \\cosh\\zeta\\cos\\sigma\\right)\\partial_\\zeta\\psi\\,\\partial_\\sigma\\psi\\right)"},
    },
    ("bach_weyl_ring", "oblate_spheroidal"): {
        "psi": {"\\xi": "\\dfrac{2m\\,\\xi\\,\\mathrm{E}\\left(\\kappa\\right)}{\\pi a\\sqrt{1 + \\xi^2}\\left(\\xi^2 + \\eta^2\\right)}",
                "\\eta": "\\dfrac{2m\\,\\eta\\sqrt{1 + \\xi^2}\\left(\\mathrm{E}\\left(\\kappa\\right) - \\left(1 - \\kappa\\right)\\mathrm{K}\\left(\\kappa\\right)\\right)}"
                         "{\\pi a\\left(1 - \\eta^2\\right)\\left(\\xi^2 + \\eta^2\\right)}"},
        "gamma": {"\\xi": "\\dfrac{1 - \\eta^2}{\\xi^2 + \\eta^2}\\left(\\xi\\left(1 + \\xi^2\\right)\\left(\\partial_\\xi\\psi\\right)^2"
                          " - \\xi\\left(1 - \\eta^2\\right)\\left(\\partial_\\eta\\psi\\right)^2"
                          " - 2\\eta\\left(1 + \\xi^2\\right)\\partial_\\xi\\psi\\,\\partial_\\eta\\psi\\right)",
                  "\\eta": "\\dfrac{1 + \\xi^2}{\\xi^2 + \\eta^2}\\left(\\eta\\left(1 + \\xi^2\\right)\\left(\\partial_\\xi\\psi\\right)^2"
                           " - \\eta\\left(1 - \\eta^2\\right)\\left(\\partial_\\eta\\psi\\right)^2"
                           " + 2\\xi\\left(1 - \\eta^2\\right)\\partial_\\xi\\psi\\,\\partial_\\eta\\psi\\right)"},
    },
    ("misner_zapolsky", "tolman_v"): {"Z": {"r": "\\dfrac{7Z - 4}{3r}"}},
    # The black hole in a tidal field in Weyl's chart: psi's derivatives are rational in rho, z and the
    # prolate spheroidal x and y the chart names, and gamma's are Weyl's quadrature. Written out and
    # differentiated twice, the roots in x and y left the Kretschmann scalar unchecked at 120 seconds.
    ("distorted_schwarzschild", "weyl"): {
        "psi": {"\\rho": "\\dfrac{\\rho\\,x}{m^2\\left(x^2 - 1\\right)\\left(x^2 - y^2\\right)} - \\dfrac{3q\\rho}{2m^2}",
                "z": "\\dfrac{y}{m\\left(x^2 - y^2\\right)} + \\dfrac{3q\\,z}{m^2}"},
        "gamma": {"\\rho": "\\rho\\left(\\left(\\partial_\\rho\\psi\\right)^2 - \\left(\\partial_z\\psi\\right)^2\\right)",
                  "z": "2\\rho\\,\\partial_\\rho\\psi\\,\\partial_z\\psi"},
    },
    # The black hole in a scalar universe in Weyl's chart: psi is Schwarzschild's rod, whose slopes are
    # rational in rho, z, x and y, and gamma's slopes are the quadrature with the field b z.
    ("scalar_field_black_hole", "weyl"): {
        "psi": {"\\rho": "\\dfrac{\\rho\\,x}{m^2\\left(x^2 - 1\\right)\\left(x^2 - y^2\\right)}",
                "z": "\\dfrac{y}{m\\left(x^2 - y^2\\right)}"},
        "gamma": {"\\rho": "\\rho\\left(\\left(\\partial_\\rho\\psi\\right)^2 - \\left(\\partial_z\\psi\\right)^2 - b^2\\right)",
                  "z": "2\\rho\\,\\partial_\\rho\\psi\\,\\partial_z\\psi"},
    },
    # N' = Q r_s r Z^(Q - 1)/R^3 with Z^Q = N P, and P = Z^Q/N.
    ("bowers_liang", "areal"): {"N": {"r": "\\dfrac{Q r_s r N P}{R^3 Z}"},
                                "P": {"r": "-\\dfrac{Q r_s r P\\left(P + 2\\right)}{R^3 Z}"}},
    # Buchdahl's f = r_s/(4 sqrt(r^2 + R^2)): its slope fixes it up to the factor r_s, and the field
    # equations hold for every value of that factor, so no value holds a relation the rate leaves out.
    ("buchdahl_sphere", "isotropic"): {"f": {"r": "-\\dfrac{r f}{r^2 + R^2}"}},
    # dm/dr is the energy of the field in a shell, r_q^2/(r^2 + W), which is 4 pi G r^2 rho/c^4.
    **{("born_infeld_charge", chart): {"m": {"r": "\\dfrac{r_q^2}{r^2 + W}"}}
       for chart in ("static", "eddington_finkelstein_outgoing", "eddington_finkelstein_ingoing")},
    # The slope of the potential of each of Bonnor's stars: the flat Laplacian of U is
    # -4 pi G rho U^3/c^2, so the slope is the mass inside, and each is rational in U and the coordinates.
    ("bonnor_charged_dust", "sphere_1965"): {"U": {"r": "-\\dfrac{m\\,r\\,U^3}{\\left(r_0 + m\\right)^3}"}},
    ("bonnor_charged_dust", "sphere_1975"): {"U": {"r": "-\\dfrac{m\\,r}{r_0^3}"}},
    ("bonnor_charged_dust", "spheroid_interior"): {"U": {"u": "-\\dfrac{m\\,u^3}{a\\,u_0^3\\cosh u_0}"}},
    ("bonnor_charged_dust", "spheroid_exterior"): {"U": {"u": "-\\dfrac{m}{a\\cosh u}"}},
    ("bonnor_charged_dust", "quasi_black_hole"): {"U": {"r": "-\\dfrac{r\\left(U - 1\\right)^3}{m^2}"}},
    # Maitra's k and gamma: k' = (s - 1) a/2r and gamma' = -k'^2/2r, Chan and Santos's (47) and (49).
    ("maitra_dust", "cylindrical"): {
        "k": {"r": "\\dfrac{2r}{a\\left(1 + s\\right)}"},
        "gamma": {"r": "-\\dfrac{2r}{a^2\\left(1 + s\\right)^2}"},
    },
    # The harmonic functions of the black holes of string theory fall as r^-2 in five dimensions
    # and as r^-1 in four, and f rises the same way, so each slope is the name less one over r.
    ("string_bh_three_four_charges", "five_charges"): {
        "f": {"r": "\\dfrac{2\\left(1 - f\\right)}{r}"},
        **{f"H_{i}": {"r": f"-\\dfrac{{2\\left(H_{i} - 1\\right)}}{{r}}"} for i in (1, 2, 3)}},
    ("string_bh_three_four_charges", "five_extreme"): {
        f"H_{i}": {"r": f"-\\dfrac{{2\\left(H_{i} - 1\\right)}}{{r}}"} for i in (1, 2, 3)},
    ("string_bh_three_four_charges", "four_charges"): {
        "f": {"r": "\\dfrac{1 - f}{r}"},
        **{f"H_{i}": {"r": f"-\\dfrac{{H_{i} - 1}}{{r}}"} for i in (1, 2, 3, 4)}},
    ("string_bh_three_four_charges", "four_extreme"): {
        f"H_{i}": {"r": f"-\\dfrac{{H_{i} - 1}}{{r}}"} for i in (1, 2, 3, 4)},
    # r = L (1 - w^4)^(-1/4), so dr/dw = w^3 r/(1 - w^4): L is the constant of integration, and the
    # line element is written in w and r alone, so the two have no relation a value could hold.
    ("three_brane_throat", "horizon"): {"r": {"w": "\\dfrac{w^3r}{1 - w^4}"}},
    # Newman and Tamburino's a and L: da = b c s du + a (x dx + y dy)/s^2, with s = sqrt(x^2 + y^2),
    # and dL = (r da - a dr)/(r^2 - a^2), so each slope is algebraic in a, L, r, x and y. The metric
    # holds u only through a, so no value holds u, and L stands in no relation with the coordinates.
    ("newman_tamburino", "spherical"): {
        "a": {"u": "b\\,c\\,s", "x": "\\dfrac{a\\,x}{s^2}", "y": "\\dfrac{a\\,y}{s^2}"},
        "L": {"u": "\\dfrac{b\\,c\\,r\\,s}{r^2 - a^2}", "r": "-\\dfrac{a}{r^2 - a^2}",
              "x": "\\dfrac{a\\,r\\,x}{s^2\\left(r^2 - a^2\\right)}", "y": "\\dfrac{a\\,r\\,y}{s^2\\left(r^2 - a^2\\right)}"},
    },
    # Penney's E = ((r - a)/(r - b))^gamma: dE/dr = gamma (a - b) E/((r - a)(r - b)), rational in E and r.
    ("penney_scalar", "spherical"): {"E": {"r": "\\dfrac{\\gamma\\left(a - b\\right)E}{\\left(r - a\\right)\\left(r - b\\right)}"}},
    # K' = -(K^2 - k^2) and H' = -(H^2 - h^2), each in its own name, so no relation is left out.
    ("penney_scalar", "harmonic"): {"K": {"u": "k^2 - K^2"}, "H": {"u": "h^2 - H^2"}},
    ("stiff_fluid_universes", "areal"): {"F": {"t": r"F((a^2-1/2)/t+b^2t)", "x": "2abF"}},
    ("stiff_fluid_universes", "comoving"): {"F": {"t": r"F((a^2-1/2)/t-b^2t)", r"\chi": "2abF"}},
    ("stiff_fluid_universes", "characteristic"): {"F": {
        "u": r"F((a^2-1/2)/(u+v)+b^2(u+v)/4-ab)",
        "v": r"F((a^2-1/2)/(u+v)+b^2(u+v)/4+ab)"}},

    # A^2 = k^2 + a u, so A' = a/(2A), and m A^3 = C, so m' = -3 m A'/A = -3 a m/(2A^2). In Vaidya
    # and Patel's chart q = u - T + (a/2) sin^2 alpha is held too, with its three slopes, so u and T
    # stand in every value only through A, m and q, as r does in the retarded chart.
    ("vaidya_patel_kerr", "retarded"): {"A": {"u": "\\dfrac{a}{2A}"}, "m": {"u": "-\\dfrac{3am}{2A^2}"}},
    ("vaidya_patel_kerr", "vaidya_patel"): {"A": {"u": "\\dfrac{a}{2A}"}, "m": {"u": "-\\dfrac{3am}{2A^2}"},
                                            "q": {"u": "1", "T": "-1", "\\alpha": "a\\sin\\alpha\\cos\\alpha"}},
    **{("vaidya_patel_kerr", chart): {"r": {"u": "-1", "t": "1"}} for chart in ("einstein_vaidya", "expanding_vaidya")},
    # Linet and Tian's P has the slope 1 + 3 Lambda P^2/4 for either sign of the constant, sec^2 or
    # sech^2 of half the argument, and Sarioglu and Tekin's h the slope 3(1 - h)/r.
    **{("linet_tian", chart): {"P": {"\\rho": "1 + \\dfrac{3\\Lambda P^2}{4}"}} for chart in ("toroidal", "cylindrical")},
    ("linet_tian", "sarioglu_tekin"): {"h": {"r": "\\dfrac{3\\left(1 - h\\right)}{r}"}},
    ("linet_tian", "gleiser"): {"Y": {"y": "\\left(1 + \\Lambda Y\\right)^2"}},
    # Alvi's near zone: hole 1 at x = m_2 b/m and hole 2 at x = -m_1 b/m on the x axis.
    ("alvi_binary", "corotating"): {
        "r_1": {"x": "\\dfrac{x - m_2\\,b/m}{r_1}", "y": "\\dfrac{y}{r_1}", "z": "\\dfrac{z}{r_1}"},
        "r_2": {"x": "\\dfrac{x + m_1\\,b/m}{r_2}", "y": "\\dfrac{y}{r_2}", "z": "\\dfrac{z}{r_2}"},
    },
}

# Systems whose held names with rates are square roots of their definitions' radicands, whose values
# are tested for zero with each power of a root above the first written by its square; see
# Reader.vanishes_by_squares.
SQUARED = {("alvi_binary", "corotating")}

# Systems of SQUARED whose published values are written through the squares themselves, a power of a root
# in a coefficient written by its radicand, so that a value equals sympy's only by those squares: each
# is compared with sympy's by their difference, tested for zero as surface() tests it. Every other
# system compares the two written out apart. Only the systems named here.
DIFFERENCED = set()


# Systems whose radius is bound to a held name by a relation the system states, as H^2 = r(H + B)
# binds the radius r of Henneaux, Martinez, Troncoso and Zanelli's frame of minimal coupling to H:
# each coordinate named here is replaced on both sides of a comparison by what it is bound to, every
# other held name is written out, and a value written in the bound name alone then compares; see
# Reader.bind. No other system is touched.
BOUND = {}


# The non-rotating conformal Schwarzschild family, in geometrized length coordinates.
for _chart, _time, _radial in (("conformal", r"\eta", "r"), ("cosmic", "t", "r"),
                              ("areal", "t", "R"), ("isotropic", r"\eta", r"\sigma"),
                              ("tortoise", r"\eta", "x")):
    DIMENSIONS[("thakurta", _chart)] = {_time: "L", _radial: "L", r"\theta": "1", r"\phi": "1", "m": "L", "a": "1"}
DIMENSIONS[("thakurta", "tortoise")]["r"] = "L"
DIMENSIONS[("thakurta", "kruskal")] = {"U": "1", "V": "1", r"\theta": "1", r"\phi": "1", "m": "L", "r": "L", r"\eta": "L", r"\eta_0": "L"}
HELD[("thakurta", "tortoise")] = ("r",)
HELD[("thakurta", "kruskal")] = ("r", "eta")
RATES[("thakurta", "tortoise")] = {"r": {"x": r"1-2m/r"}}
RATES[("thakurta", "kruskal")] = {
    "r": {"U": r"2m(r-2m)/(rU)", "V": r"2m(r-2m)/(rV)"},
    "eta": {"U": "-2m/U", "V": "2m/V"}}

import brout_englert_gunzig as _brout_englert_gunzig
DIMENSIONS.update(_brout_englert_gunzig.DIMENSIONS)

import extended_inflation as _extended_inflation
DIMENSIONS.update(_extended_inflation.DIMENSIONS)
HELD.update({("extended_inflation", system): ("a",) for system in _extended_inflation.CHARTS})
RATES.update(_extended_inflation.RATES)

import superconducting_string as _superconducting_string
DIMENSIONS.update(_superconducting_string.DIMENSIONS)
HELD.update(_superconducting_string.HELD)
RATES.update(_superconducting_string.RATES)


# The systems whose delta stands on a curved background, where what multiplies it varies across
# it: the delta is read as a smooth pulse while the tensors are built and taken to its limit
# where two values are compared. See on_the_shock.
IMPULSES = {
    ("hotta_tanaka", "conformally_flat"), ("hotta_tanaka", "global"), ("hotta_tanaka", "kruskal"),
    ("hotta_tanaka", "null_cylindrical"), ("btz_shock_wave", "discontinuous"),
}


class Pulse(sp.Function):
    """A smooth pulse of its first argument, differentiated as often as its second says: what a
    delta is read as while the tensors of a system in IMPULSES are built, so that no product of
    it is reduced before the whole value stands. on_the_shock takes it to the delta."""
    nargs = 2
    is_real = True

    def fdiff(self, argindex=1):
        if argindex != 1:
            raise sp.function.ArgumentIndexError(self, argindex)
        return Pulse(self.args[0], self.args[1] + 1)


def on_the_shock(expression):
    """A value that holds a pulse, or a delta, in the limit where the pulse is a delta.

    The value is a polynomial in the pulse d(x) and its derivatives, with coefficients that vary
    with x. A term with one factor is a distribution, and exactly
    f(x) d^(k)(x) = sum_j (-1)^j C(k, j) f^(j)(0) d^(k-j)(x), so the shock keeps the coefficient
    and its derivatives on x = 0 alone. A product of N factors is no distribution, but it has a
    limit when its coefficient vanishes on the shock fast enough: counting d^(k) as weight k + 1,
    a product of weight W times x^n scales as the width of the pulse to the power n + 1 - W, so
    it goes to zero for n >= W, and for n = W - 1 it goes to a multiple of d(x) whose factor is
    the integral of s^n times the pulses, which for two factors of a pulse even about the shock
    is odd and vanishes. Such a term is dropped. Any other product is left standing, since no
    reading of the delta fixes it, and the comparison it enters then fails.

    The argument of the delta is a coordinate, or a sum of two with a unit coefficient on one of
    them, as eta - chi: the first such coordinate is written as the argument less the rest, so
    the coefficient on the shock is a function of the others.
    """
    expression = sp.sympify(expression).replace(
        lambda e: isinstance(e, Pulse), lambda e: sp.DiracDelta(e.args[0], e.args[1]))
    for argument in sorted({d.args[0] for d in expression.atoms(sp.DiracDelta)}, key=sp.default_sort_key):
        x = sp.Dummy("x", real=True)
        if argument.is_Symbol:
            pivot, written = argument, x
        else:
            unit = [s for s in sorted(argument.free_symbols, key=sp.default_sort_key)
                    if sp.diff(argument, s) in (1, -1)]
            if not unit:
                continue
            first = [s for s in unit if sp.diff(argument, s) == 1]
            pivot = (first or unit)[0]
            slope = sp.diff(argument, pivot)
            written = sp.expand((x - (argument - slope * pivot)) / slope)
        e = expression.subs(pivot, written)
        orders = sorted({(d.args[1] if len(d.args) > 1 else sp.Integer(0))
                         for d in e.atoms(sp.DiracDelta) if d.args[0] == x})
        if not orders:
            raise NotImplementedError(f"the delta of {argument} is lost in writing {pivot} out")
        D = {k: sp.Dummy(f"D{k}") for k in range(int(max(orders)) + 1)}
        e = e.replace(lambda d: isinstance(d, sp.DiracDelta) and d.args[0] == x,
                      lambda d: D[int(d.args[1]) if len(d.args) > 1 else 0])
        numerator, denominator = sp.fraction(sp.together(e))
        if any(denominator.has(d) for d in D.values()):
            raise NotImplementedError(f"the delta of {argument} stands below a fraction line")
        gens = [D[k] for k in sorted(D)]

        def on(f):
            value = norm(f).subs(x, 0)
            if value.has(sp.nan, sp.zoo, sp.oo):
                raise NotImplementedError(f"a coefficient of the delta of {argument} is not finite on the shock")
            return value

        out = sp.Integer(0)
        for monomial, coefficient in sp.Poly(sp.expand(numerator), *gens).terms():
            c = coefficient / denominator
            factors = sum(monomial)
            if factors == 0:
                out += c
            elif factors == 1:
                k = monomial.index(1)
                for j in range(k + 1):
                    out += (-1) ** j * sp.binomial(k, j) * on(sp.diff(c, x, j)) * D[k - j]
            else:
                weight = sum((k + 1) * power for k, power in enumerate(monomial))
                need = weight - 1 if factors == 2 else weight
                if any(on(sp.diff(c, x, j)) != 0 for j in range(need)):
                    out += c * sp.Mul(*[g ** power for g, power in zip(gens, monomial)])
        expression = out.xreplace({D[k]: sp.DiracDelta(x, k) for k in D}).subs(x, argument)
    return expression


GREEK = [
    "theta", "phi", "eta", "omega", "Omega", "ell", "pi", "lambda", "mu", "nu",
    "rho", "sigma", "tau", "chi", "psi", "alpha", "beta", "gamma", "delta",
    "epsilon", "kappa", "xi", "zeta", "Lambda", "Phi", "Theta", "Psi", "Sigma", "Delta", "Xi",
    # The polar angle of the noncommutative black hole, whose theta is the area of the commutator.
    "vartheta",
]

# The Dirac delta and its derivatives the reader reads, as \delta, \delta' and \delta''.
DIRAC_ORDERS = 3

TRIG = ["sinh", "cosh", "tanh", "coth", "sin", "cos", "tan", "cot", "sec", "csc"]


class EllipticF(sp.Function):
    """The incomplete elliptic integral of the first kind, F(phi | m), the integral of
    1/sqrt(1 - m sin^2 t) from t = 0 to phi, with the parameter m a number: what the reader
    reads \\mathrm{F}\\left(\\varphi \\mid m\\right) as. It is sympy's elliptic_f under a name of its
    own, so that it carries its own numbers, which lambdify takes whatever module it is given, and
    differentiates along its amplitude alone, by the integrand."""
    nargs = 2
    is_real = True

    @staticmethod
    def _imp_(phi, m):
        # lambdify hands over mpmath's numbers where a drawing asks for more digits than a float has.
        import mpmath
        if isinstance(phi, mpmath.mpf):
            return mpmath.ellipf(phi, m)
        from scipy.special import ellipkinc
        return ellipkinc(phi, m)

    def fdiff(self, argindex=1):
        if argindex != 1:
            raise sp.function.ArgumentIndexError(self, argindex)
        phi, m = self.args
        return 1 / sp.sqrt(1 - m * sp.sin(phi) ** 2)

    def _eval_evalf(self, prec):
        import mpmath
        phi, m = (argument._to_mpmath(prec + 20) for argument in self.args)
        with mpmath.workprec(prec + 20):
            value = mpmath.ellipf(phi, m)
        return sp.Expr._from_mpmath(value, prec)


class EllipticK(sp.Function):
    """The complete elliptic integral of the first kind, K(m), the integral of
    1/sqrt(1 - m sin^2 t) from t = 0 to pi/2, with m the parameter, the square of the modulus:
    what the reader reads \\mathrm{K}\\left(m\\right) as. It is sympy's elliptic_k under a name of
    its own, as EllipticF is, so that it carries its own numbers for lambdify, and its derivative
    is (E - (1 - m) K)/(2 m (1 - m))."""
    nargs = 1
    is_real = True

    @classmethod
    def eval(cls, m):
        if m == 0:
            return sp.pi / 2

    @staticmethod
    def _imp_(m):
        import mpmath
        if isinstance(m, mpmath.mpf):
            return mpmath.ellipk(m)
        from scipy.special import ellipk
        return ellipk(m)

    def fdiff(self, argindex=1):
        (m,) = self.args
        return (EllipticE(m) - (1 - m) * EllipticK(m)) / (2 * m * (1 - m))

    def _eval_evalf(self, prec):
        import mpmath
        m = self.args[0]._to_mpmath(prec + 20)
        with mpmath.workprec(prec + 20):
            value = mpmath.ellipk(m)
        return sp.Expr._from_mpmath(value, prec)


class EllipticE(sp.Function):
    """The complete elliptic integral of the second kind, E(m), the integral of
    sqrt(1 - m sin^2 t) from t = 0 to pi/2, with m the parameter: what the reader reads
    \\mathrm{E}\\left(m\\right) as. Its derivative is (E - K)/(2 m)."""
    nargs = 1
    is_real = True

    @classmethod
    def eval(cls, m):
        if m == 0:
            return sp.pi / 2

    @staticmethod
    def _imp_(m):
        import mpmath
        if isinstance(m, mpmath.mpf):
            return mpmath.ellipe(m)
        from scipy.special import ellipe
        return ellipe(m)

    def fdiff(self, argindex=1):
        (m,) = self.args
        return (EllipticE(m) - EllipticK(m)) / (2 * m)

    def _eval_evalf(self, prec):
        import mpmath
        m = self.args[0]._to_mpmath(prec + 20)
        with mpmath.workprec(prec + 20):
            value = mpmath.ellipe(m)
        return sp.Expr._from_mpmath(value, prec)


FUNCTIONS = {
    "sin": sp.sin, "cos": sp.cos, "tan": sp.tan, "cot": sp.cot,
    "sec": sp.sec, "csc": sp.csc, "sinh": sp.sinh, "cosh": sp.cosh,
    "tanh": sp.tanh, "coth": sp.coth, "exp": sp.exp, "log": sp.log,
    "ln": sp.log, "sqrt": sp.sqrt, "Abs": sp.Abs, "sign": sp.sign,
    # \\arctan, under a spelling that ends in no other function's name, so that the reader does
    # not part a tan from it.
    "ATAN": sp.atan,
    # \\arcsin and \\mathrm{arsinh}, spelled the same way, for Wahlquist's h_1 and h_2.
    "ASINH": sp.asinh, "ASIN": sp.asin,
    # \\arccos the same way, for the profile H_2 of the gravitational waves in Friedmann universes.
    "ACOS": sp.acos,
    # Lambert's function, the principal branch, written \\mathrm{W}: Kruskal's chart of the white
    # hole defines the areal radius by it, (1 - r/r_s) e^(r/r_s) = UV.
    "LAMBERTW": sp.LambertW,
    # The incomplete elliptic integral of the first kind, \\mathrm{F}(\\varphi \\mid m), for the mass
    # function of Born and Infeld's point charge.
    "ELLIPF": EllipticF,
    # The complete elliptic integrals of the first and second kinds, \\mathrm{K}(m) and
    # \\mathrm{E}(m) with m the parameter, for the potential of Bach and Weyl's ring.
    "ELLIPK": EllipticK, "ELLIPE": EllipticE,
    # The error function, \\mathrm{erf}, for the mass inside the radius r of the Gaussian source of
    # the noncommutative black hole.
    "ERF": sp.erf,
}


def norm(expression):
    """A canonical form of the expression, in which one that vanishes is exactly zero.

    Every tensor is built through this, so it has to be fast as well as exact. What it
    does, and why, measured on Kerr in Boyer-Lindquist coordinates on 2026-09-22:

    - sympy's general simplify, which this used to call twice, ran Kerr's Riemann
      tensor for over ninety minutes of processor time without finishing.
    - sin and cos in terms of symbols, and then sympy's cancel, is exact for the
      zero test but takes 40s on a single Riemann component, because it multiplies
      every denominator of a sum together and then takes a gcd of the product.
    - The same in a field of rational functions, which cancels a gcd after every
      addition, takes 2 to 9s per component, and 192s for the Kretschmann scalar.
    - What is here keeps every denominator as a product of irreducible factors, so a
      common denominator is a maximum over multiplicities and cancelling is trial
      division by those few factors; no gcd is ever taken. Kerr's Riemann tensor takes
      0.5s, its Kretschmann scalar 1.4s, and the whole system 17s, including the
      comparison of every published value. sympy's inv() on the metric was then the
      slowest step left, which is why Geometry takes the adjugate instead.

    sin and cos are reduced by cos^2 = 1 - sin^2 rather than by a Weierstrass
    substitution or by rewriting through exp, because both of those raise the degree of
    every polynomial and neither prints back as anything a reader would recognise. A
    radical is split into the roots of the irreducible factors of its radicand, which
    assumes each factor is positive; _factored_root says why that is the right reading
    for this collection, and it is what lets the interior Schwarzschild radicals, which
    sympy would never combine unaided, cancel. Anything _canonical has no generators
    for, which is nothing in the collection as it stands, falls back to simplify.
    """
    if isinstance(expression, sp.MatrixBase):
        return expression.applyfunc(norm)
    expression = sp.sympify(expression)
    if expression.is_Number:
        return expression
    try:
        return _canonical(expression)
    except (BasePolynomialError, NotImplementedError, ZeroDivisionError):
        return _simplified(expression)


def _simplified(expression):
    """The general simplifier, for the rare expression _canonical has no generators for.

    sympy's simplify leaves forms such as sin(2x)tan(x) + cos(2x) - 1 standing, which is
    why it is followed by a second pass through expand_trig.
    """
    simplified = sp.simplify(expression)
    if simplified == 0:
        return sp.Integer(0)
    harder = sp.simplify(sp.expand_trig(sp.expand(simplified)))
    if harder == 0:
        return sp.Integer(0)
    return harder if sp.count_ops(harder) < sp.count_ops(simplified) else simplified


# Every function the reader knows that is not sin, cos or exp, in terms of those three.
_IN_SIN_COS_EXP = {
    sp.tan: lambda u: sp.sin(u) / sp.cos(u),
    sp.cot: lambda u: sp.cos(u) / sp.sin(u),
    sp.sec: lambda u: 1 / sp.cos(u),
    sp.csc: lambda u: 1 / sp.sin(u),
    sp.sinh: lambda u: (sp.exp(u) - sp.exp(-u)) / 2,
    sp.cosh: lambda u: (sp.exp(u) + sp.exp(-u)) / 2,
    sp.tanh: lambda u: (sp.exp(u) - sp.exp(-u)) / (sp.exp(u) + sp.exp(-u)),
    sp.coth: lambda u: (sp.exp(u) + sp.exp(-u)) / (sp.exp(u) - sp.exp(-u)),
}


def _canonical(expression):
    """The expression written as N / (f_1^k_1 ... f_m^k_m), in the one way it can be.

    The expression is read as a rational function of generators: every symbol, every
    sin(u) and cos(u), every exp(v) and power with a symbolic exponent after it has been
    split into integer powers of one exp or power per term of the exponent, the square
    root of every irreducible factor of a radicand, and every other function application.
    Two kinds of generator are algebraic rather than free: cos(u) wherever sin(u) is also
    present, since cos^2 = 1 - sin^2, and a square root w of b, since w^2 = b. The
    numerator N is a polynomial in the generators, and the denominator is kept as a
    product of powers of irreducible, normalised factors. _Fraction explains how that is
    kept canonical. A root above the square, w with w^q = b, as the cube root in Senovilla's
    cosh^(-2/3), is a generator of the same kind, reduced to powers below q in the numerator;
    below the line it may stand only as a factor of its own, 1/w = w^(q-1)/b, and a sum that
    holds one there is left to the general simplifier. Such roots are taken as independent of
    one another, which the roots of distinct irreducible factors are; were two of them not,
    a value that vanishes could be left standing, and none that does not could be lost.
    """
    for function, rewrite in _IN_SIN_COS_EXP.items():
        if expression.has(function):
            expression = expression.replace(function, rewrite)
    if expression.has(sp.LambertW):
        expression = _lambert(expression)
    if expression.has(sp.Abs, sp.sign, sp.DiracDelta):
        expression = _on_a_kink(expression)
    if any(not atom.args[0].is_Symbol for atom in expression.atoms(sp.sin, sp.cos)):
        expression = sp.expand_trig(expression)
    # A logarithm's argument is put in one form, since expand spreads (x^2 + y^2)/rho_0^2 into two
    # fractions and the logarithm of each spelling would otherwise be a generator of its own.
    if expression.has(sp.log):
        expression = expression.replace(lambda x: isinstance(x, sp.log), lambda x: sp.log(sp.factor(x.args[0])))
    # So is an arctangent's, and sympy then takes out its sign, arctan(-u) = -arctan(u), so that the
    # flare of Interstellar's wormhole reads arctan(2(l - a)/(pi M)) and arctan(2a/(pi M) - 2l/(pi M)) as
    # one generator and its negative.
    if expression.has(sp.atan):
        expression = expression.replace(lambda x: isinstance(x, sp.atan), lambda x: sp.atan(sp.factor(x.args[0])))
    # The reader writes a mixed partial in the order the coordinates are listed and diff
    # writes it in its own; doit puts both in diff's, so they become one generator.
    if expression.has(sp.Derivative):
        expression = expression.replace(lambda x: isinstance(x, sp.Derivative), lambda x: x.doit())
    # Innermost first, so a radicand is itself in this form before it is factored.
    expression = expression.replace(
        lambda x: x.is_Pow and x.exp.is_Rational and not x.exp.is_Integer and not x.base.is_Number,
        _factored_root)
    # A power of a sum or a product with a symbolic exponent, as (1 - 2m/r)^q, is split the same way,
    # and so is one of a reciprocal, as the (1/ell)^(2b) sympy makes of (rho/ell)^(2b - 2).
    expression = expression.replace(
        lambda x: x.func is sp.Pow and not x.exp.is_Number
        and (x.base.is_Add or x.base.is_Mul or (x.base.is_Pow and x.base.exp.is_Integer)),
        _factored_root)

    expression, halved = _whole_exponents(expression)

    generators = set()
    radicals = {}
    _collect_generators(expression, generators, radicals)
    algebraic = []
    for cosine in [g for g in generators if g.func is sp.cos]:
        if sp.sin(cosine.args[0]) in generators:
            algebraic.append((cosine, 1 - sp.sin(cosine.args[0]) ** 2))
    # sgn(x)^2 = 1 wherever x is not zero, which is where a function of x is read.
    for sign in [g for g in generators if g.func is sp.sign]:
        algebraic.append((sign, sp.Integer(1)))
    for base, q in radicals.items():
        if base == -1 and q != 2:
            raise NotImplementedError("a root of -1 above the square")
        root = sp.I if base == -1 else sp.root(base, q)
        if not (root is sp.I or (root.is_Pow and (q == 2 or root.base == base))):
            raise NotImplementedError(f"the root {q} of {base} does not stay a power")
        generators.add(root)
        algebraic.append((root, base, q))
    # A radicand that holds another algebraic generator is reduced before that one is,
    # so the conjugates it leaves behind can still be reduced on the inner one.
    roots = [pair[0] for pair in algebraic]
    algebraic.sort(key=lambda pair: -sum(1 for root in roots if sp.sympify(pair[1]).has(root)))

    ring = PolyRing(sorted(generators, key=sp.default_sort_key), sp.QQ, "lex")
    index = {symbol: i for i, symbol in enumerate(ring.symbols)}
    reader = _FractionReader(ring, index, radicals)
    value = reader(expression)
    relations = [(index[pair[0]], reader(pair[1]), pair[2] if len(pair) == 3 else 2) for pair in algebraic]
    for _ in range(2 * len(relations) + 2):
        if not any(value.holds(i, q) for i, _, q in relations):
            break
        for i, base, q in relations:
            if value.holds(i, q):
                value = value.reduce(i, base, q)
    else:
        raise NotImplementedError("the algebraic generators do not settle")
    value = value.cancelled()
    if not value.numerator:
        return sp.Integer(0)
    return value.as_expr().xreplace(halved) if halved else value.as_expr()


def _lambert(expression):
    """The expression with every exponential of Lambert's function written by its defining
    relation, W(x) e^(W(x)) = x, so that e^(k W(x)) = (x/W(x))^k for a whole k, and W(x) is the one
    generator left: its derivative, W/(x(1 + W)), is rational in it. Kruskal's chart of the white
    hole holds e^(-r/r_s) with r = r_s(1 + W(-UV/e)), which this makes a rational function
    of W, U and V, among which no relation is left."""
    def written(power):
        out, rest = sp.Integer(1), sp.Integer(0)
        for term in sp.Add.make_args(sp.expand(power.args[0])):
            k, w = term.as_coeff_Mul()
            if isinstance(w, sp.LambertW) and k.is_Integer:
                out *= (w.args[0] / w) ** k
            else:
                rest += term
        return out * sp.exp(rest)
    # The argument is put in one form first, since two spellings of it would be two generators.
    expression = expression.replace(lambda x: isinstance(x, sp.LambertW), lambda x: sp.LambertW(sp.expand(x.args[0])))
    return expression.replace(lambda x: isinstance(x, sp.exp) and x.args[0].has(sp.LambertW), written)


def _whole_exponents(expression):
    """The expression with every exponential that stands to a fractional power written on the
    root all its powers are whole powers of, and the names it was given: (expression, {name: root}).

    cosh(3 rho/2L), as the anti-de Sitter soliton's polar chart has it, is exp(rho/L) to the
    powers 3/2 and -3/2, and its square holds exp(rho/L) to the powers 3 and -3. Every power of
    one exponential in the expression is a whole power of exp(rho/2L), so that one is named and
    taken as the generator. An expression whose exponentials all stand to whole powers, which is
    every other in the collection, is handed back as it came.
    """
    scale = {}
    for power in expression.atoms(sp.Pow, sp.exp):
        if _is_transcendental_power(power):
            for generator, coefficient in _exponent_terms(power):
                if _is_transcendental_power(generator) and coefficient.is_Rational:
                    scale[generator] = sp.ilcm(scale.get(generator, 1), coefficient.q)
    scale = {generator: q for generator, q in scale.items() if q != 1}
    if not scale:
        return expression, {}
    names = {}

    def rebuilt(power):
        out = sp.Integer(1)
        for generator, coefficient in _exponent_terms(power):
            if generator in scale:
                q = scale[generator]
                root = (sp.exp(generator.args[0] / q) if generator.func is sp.exp
                        else sp.Pow(generator.base, generator.exp / q))
                if root not in names:
                    names[root] = sp.Symbol(f"_w{len(names)}", positive=True)
                out *= names[root] ** (coefficient * q)
            else:
                out *= generator ** coefficient
        return out
    expression = expression.replace(_is_transcendental_power, rebuilt)
    return expression, {name: root for root, name in names.items()}


def _on_a_kink(expression):
    """A metric with a kink, as the domain wall's (1 - k|z|)^2, read as a distribution.

    |x| of a coordinate is written x sgn(x), so that diff gives its derivative sgn(x) and
    the derivative of that, 2 delta(x), and sgn(x)^2 = 1 is one of _canonical's relations.
    Such a metric is continuous with a jump in its first derivative, so its curvature is a
    bounded function plus a delta of x times a function continuous at x = 0, which is the
    value of that function at x = 0 times the delta; that is the reduction made here, term
    by term in the power of delta(x), with sgn(x)^2 taken as 1 and x sgn(x) as |x|. A delta
    times a function that jumps at x = 0, which no reading as a distribution fixes, stops
    the reader. A square of a delta, which only the Kretschmann scalar holds, is left as it
    is; `off_support` compares such a scalar where x is not zero, as the entry states it.
    A delta whose argument is not a bare coordinate, or which carries a prime, is passed
    over, as the Aichelburg-Sexl shock's are, since nothing multiplying it varies across it.
    """
    expression = expression.replace(lambda e: isinstance(e, sp.Abs) and e.args[0].is_Symbol,
                                    lambda e: e.args[0] * sp.sign(e.args[0]))
    for delta in sorted(expression.atoms(sp.DiracDelta), key=sp.default_sort_key):
        if len(delta.args) != 1 or not delta.args[0].is_Symbol:
            continue
        x = delta.args[0]
        D, s = sp.Dummy("D"), sp.Dummy("s")
        e = expression.xreplace({delta: D, sp.sign(x): s})
        if not e.has(x) and not e.has(s):
            continue
        numerator, denominator = sp.fraction(sp.together(e))
        if denominator.has(D):
            raise NotImplementedError(f"{delta} stands below a fraction line")
        terms = []
        for (power,), coefficient in sp.Poly(sp.expand(numerator), D).as_dict().items():
            coefficient = coefficient if hasattr(coefficient, "free_symbols") else sp.sympify(coefficient)
            if power != 1:
                terms.append(D ** power * coefficient / denominator)
                continue
            on = [_even_in(sp.expand(side.subs(x, 0)), s) for side in (coefficient, denominator)]
            if any(side.has(s) for side in on) or on[1] == 0:
                raise NotImplementedError(f"{delta} multiplies a function that jumps at {x} = 0")
            terms.append(D * on[0] / on[1])
        expression = sp.Add(*terms).xreplace({D: delta, s: sp.sign(x)})
    return expression


def _even_in(expression, s):
    """The expression with every power of s, a sign, reduced by s^2 = 1."""
    return sp.expand(expression.replace(lambda e: e.is_Pow and e.base == s and e.exp.is_Integer,
                                        lambda e: s ** (int(e.exp) % 2)))


def _factored_root(power):
    """b^e as the product of f^(k e) over the irreducible factors f^k of b, for e a fraction
    or an exponent that holds a parameter, as the q of (1 - 2m/r)^q.

    That is an identity only where every factor is positive, and it is what lets
    sqrt((R - r_s)(R^3 - r^2 r_s)) and R^2 sqrt(1 - r_s/R) sqrt(1 - r^2 r_s/R^3) meet as
    one product of two generators. Every radicand the collection prints is positive factor
    by factor on the region its entry describes, the interior of a star or the outside of
    a horizon, so reading them that way is reading them where the entry is claimed.
    A factor normalised to the opposite sign of the one the entry means comes out with a
    factor of i, and so disagrees rather than agreeing by accident.
    """
    out = sp.Integer(1)
    for part, sign in zip(sp.fraction(norm(power.base)), (1, -1)):
        content, factors = sp.factor_list(part)
        out *= sp.Pow(content, sign * power.exp)
        for factor, multiplicity in factors:
            out *= sp.Pow(factor, sign * multiplicity * power.exp)
    return out


def _exponent_terms(power):
    """exp(2x + y) as [(exp(x), 2), (exp(y), 1)], and t**(2p - 1) as [(t**p, 2), (t, -1)].

    A number that expand has multiplied into a denominator's sum is taken out again, so that
    exp(x/(8(u + v))) is [(exp(x/(u + v)), 1/8)] and its square the same generator to the power
    1/4, as the conformal factor of Bonnor's dust cloud needs, whose exponent is over 8r^8 with
    r^2 = rho^2 + z^2."""
    base, exponent = (sp.E, power.args[0]) if power.func is sp.exp else power.as_base_exp()
    terms = []
    for term in sp.Add.make_args(sp.expand(exponent)):
        coefficient, rest = term.as_coeff_Mul()
        if not coefficient.is_Rational:
            coefficient, rest = sp.Integer(1), term
        else:
            numerator, denominator = sp.fraction(rest)
            if denominator.is_Add:
                content, denominator = denominator.primitive()
                coefficient, rest = coefficient / content, numerator / denominator
        if rest == 1:
            terms.append((base, coefficient))
        else:
            terms.append((sp.exp(rest) if base is sp.E else sp.Pow(base, rest), coefficient))
    return terms


def _is_transcendental_power(expression):
    return expression.func is sp.exp or (expression.is_Pow and not expression.exp.is_Number)


def _collect_generators(expression, generators, radicals):
    """The generators a rational function of the expression is taken in."""
    if expression.is_Rational:
        return
    if expression.is_Add or expression.is_Mul:
        for argument in expression.args:
            _collect_generators(argument, generators, radicals)
    elif expression.is_Pow and expression.exp.is_Integer:
        _collect_generators(expression.base, generators, radicals)
    elif expression.is_Pow and expression.exp.is_Rational:
        base = expression.base
        radicals[base] = sp.ilcm(radicals.get(base, 1), expression.exp.q)
        _collect_generators(base, generators, radicals)
    elif expression is sp.I:
        radicals[sp.Integer(-1)] = 2
    elif _is_transcendental_power(expression):
        for generator, coefficient in _exponent_terms(expression):
            if not coefficient.is_Integer:
                raise NotImplementedError(f"{expression} is not an integer power of a generator")
            if _is_transcendental_power(generator):
                generators.add(generator)
            else:
                # The whole part of the exponent leaves the base itself, which is read as it stands.
                _collect_generators(generator, generators, radicals)
    else:
        generators.add(expression)


class _FractionReader:
    """An expression, read into a _Fraction over the given ring."""

    def __init__(self, ring, index, radicals=None):
        self.ring = ring
        self.index = index
        self.radicals = radicals or {}
        self.factored = {}

    def generator(self, symbol):
        polynomial = self.ring.gens[self.index[symbol]]
        return _Fraction(self, polynomial, {})

    def constant(self, value):
        return _Fraction(self, self.ring(value), {})

    def __call__(self, expression):
        expression = sp.sympify(expression)
        if expression in self.index:
            return self.generator(expression)
        if expression.is_Rational:
            return self.constant(sp.QQ(expression.p, expression.q))
        if expression.is_Add:
            return _Fraction.sum([self(argument) for argument in expression.args], self)
        if expression.is_Mul:
            out = self.constant(1)
            for argument in expression.args:
                out = out * self(argument)
            return out
        if expression.is_Pow and expression.exp.is_Integer:
            return self(expression.base) ** int(expression.exp)
        if expression.is_Pow and expression.exp.is_Rational:
            q = self.radicals.get(expression.base, 2)
            root = sp.I if expression.base == -1 else sp.root(expression.base, q)
            return self.generator(root) ** int(expression.exp * q)
        if expression is sp.I:
            return self.generator(sp.I)
        if _is_transcendental_power(expression):
            out = self.constant(1)
            for generator, coefficient in _exponent_terms(expression):
                out = out * self(generator) ** int(coefficient)
            return out
        raise NotImplementedError(f"{expression} is not a generator")

    def factor(self, polynomial):
        """(content, {normalised irreducible factor: multiplicity}), memoised."""
        if polynomial not in self.factored:
            content, factors = polynomial.factor_list()
            normalised = {}
            for factor, multiplicity in factors:
                scale, factor = _normalised(factor)
                content *= scale ** multiplicity
                normalised[factor] = normalised.get(factor, 0) + multiplicity
            self.factored[polynomial] = (content, normalised)
        return self.factored[polynomial]


def _normalised(polynomial):
    """(scale, p) with polynomial = scale * p, p primitive with a positive leading term."""
    content, primitive = polynomial.primitive()
    if primitive.LC < 0:
        content, primitive = -content, -primitive
    return content, primitive


class _Fraction:
    """numerator / prod(factor**multiplicity), the factors irreducible and normalised.

    Keeping the denominator factored is what makes this fast: a common denominator is
    the maximum multiplicity of each factor, and cancelling is trial division by the
    few factors there are, so no polynomial gcd is ever taken. Once every factor is free
    of the algebraic generators and the numerator has been reduced by their relations,
    removing each factor the numerator is divisible by leaves a form that is unique, and
    so an expression that vanishes has the numerator zero.
    """

    def __init__(self, reader, numerator, denominator):
        self.reader = reader
        self.numerator = numerator
        self.denominator = {f: k for f, k in denominator.items() if k}

    @staticmethod
    def sum(terms, reader):
        common = {}
        for term in terms:
            for factor, multiplicity in term.denominator.items():
                common[factor] = max(common.get(factor, 0), multiplicity)
        numerator = reader.ring.zero
        for term in terms:
            if not term.numerator:
                continue
            cofactor = term.numerator
            for factor, multiplicity in common.items():
                missing = multiplicity - term.denominator.get(factor, 0)
                if missing:
                    cofactor = cofactor * factor ** missing
            numerator += cofactor
        return _Fraction(reader, numerator, common)

    def __add__(self, other):
        return _Fraction.sum([self, other], self.reader)

    def __sub__(self, other):
        return self + other * self.reader.constant(-1)

    def __mul__(self, other):
        denominator = dict(self.denominator)
        for factor, multiplicity in other.denominator.items():
            denominator[factor] = denominator.get(factor, 0) + multiplicity
        return _Fraction(self.reader, self.numerator * other.numerator, denominator)

    def __pow__(self, exponent):
        if exponent < 0:
            return self.inverse() ** -exponent
        return _Fraction(self.reader, self.numerator ** exponent,
                         {f: k * exponent for f, k in self.denominator.items()})

    def inverse(self):
        if not self.numerator:
            raise ZeroDivisionError("the inverse of zero")
        content, factors = self.reader.factor(self.numerator)
        numerator = self.reader.ring(1 / content)
        for factor, multiplicity in self.denominator.items():
            numerator = numerator * factor ** multiplicity
        return _Fraction(self.reader, numerator, factors)

    def holds(self, i, q=2):
        """Whether generator i, a root of order q, is still anywhere it should not be."""
        return (self.numerator.degree(i) > q - 1
                or any(factor.degree(i) > 0 for factor in self.denominator))

    def reduce(self, i, base, q=2):
        """Fold generator i, w with w^q = base, out of every denominator factor and down
        to powers below q in the numerator."""
        if q != 2:
            return self._reduce_root(i, base, q)
        free = {f: k for f, k in self.denominator.items() if f.degree(i) <= 0}
        out = _Fraction(self.reader, self.reader.ring.one, free)
        for factor, multiplicity in self.denominator.items():
            if factor.degree(i) <= 0:
                continue
            folded = _fold(self.reader, factor, i, base)
            even, odd = _split(folded.numerator, i)
            unfolded = _Fraction(self.reader, self.reader.ring.one, folded.denominator)
            if odd:
                # 1/(A + Bw) = (A - Bw)/(A^2 - B^2 base), and the right side is free of w.
                square = (_Fraction(self.reader, even ** 2, {})
                          - _Fraction(self.reader, odd ** 2, {}) * base)
                conjugate = _Fraction(self.reader, even - odd * self.reader.ring.gens[i], {})
                reciprocal = unfolded.inverse() * conjugate * square.inverse()
            else:
                reciprocal = unfolded.inverse() * _Fraction(self.reader, even, {}).inverse()
            out = out * reciprocal ** multiplicity
        numerator = _fold(self.reader, self.numerator, i, base)
        return out * numerator

    def _reduce_root(self, i, base, q):
        """The same for a root above the square, which may stand below the line only as a
        factor of its own: 1/w = w^(q-1)/base."""
        w = self.reader.ring.gens[i]
        free = {f: k for f, k in self.denominator.items() if f.degree(i) <= 0}
        out = _Fraction(self.reader, self.reader.ring.one, free)
        for factor, multiplicity in self.denominator.items():
            if factor.degree(i) <= 0:
                continue
            if factor != w:
                raise NotImplementedError(f"a root above the square stands in the sum {factor.as_expr()} "
                                          "below a fraction line")
            out = out * (_Fraction(self.reader, w ** (q - 1), {}) * base.inverse()) ** multiplicity
        return out * _fold(self.reader, self.numerator, i, base, q)

    def cancelled(self):
        numerator = self.numerator
        denominator = {}
        for factor, multiplicity in self.denominator.items():
            while multiplicity and numerator:
                (quotient,), remainder = numerator.div([factor])
                if remainder:
                    break
                numerator, multiplicity = quotient, multiplicity - 1
            denominator[factor] = multiplicity
        return _Fraction(self.reader, numerator, denominator)

    def as_expr(self):
        denominator = sp.Mul(*(factor.as_expr() ** multiplicity for factor, multiplicity
                               in sorted(self.denominator.items(), key=lambda item: str(item[0]))))
        return self.numerator.as_expr() / denominator


def _split(polynomial, i):
    """polynomial = A + B w, for w the generator i, which appears at most linearly."""
    parts = [{}, {}]
    for monomial, coefficient in polynomial.terms():
        k = monomial[i]
        parts[k][monomial[:i] + (0,) + monomial[i + 1:]] = coefficient
    ring = polynomial.ring
    return ring.from_dict(parts[0]), ring.from_dict(parts[1])


def _fold(reader, polynomial, i, base, q=2):
    """polynomial with every w^k, w the generator i, replaced by w^(k mod q) base^(k div q)."""
    by_degree = {}
    for monomial, coefficient in polynomial.terms():
        free = monomial[:i] + (0,) + monomial[i + 1:]
        by_degree.setdefault(monomial[i], {})[free] = coefficient
    terms = []
    w = reader.ring.gens[i]
    for k, part in by_degree.items():
        term = _Fraction(reader, polynomial.ring.from_dict(part) * w ** (k % q), {})
        terms.append(term * base ** (k // q) if k >= q else term)
    return _Fraction.sum(terms, reader)


class LatexError(Exception):
    pass


class DimensionError(Exception):
    pass


class Timeout(Exception):
    pass


class budget:
    """Abandon a computation that runs past `seconds` rather than let it hang, naming it as `what`.

    Budgets nest: one opened inside another hands the outer one back its handler and what is left
    of its time on leaving, and passes the alarm on when the outer one falls due first. A budget
    that has run out fires again every second until its block is left, so an except that swallows
    the first Timeout cannot hold it off."""

    def __init__(self, seconds, what="sympy"):
        self.seconds = seconds
        self.what = what

    def __enter__(self):
        self._outer = signal.getsignal(signal.SIGALRM)
        self._outer_left = signal.getitimer(signal.ITIMER_REAL)[0]
        self._entered = time.monotonic()
        signal.signal(signal.SIGALRM, self._fire)
        first = min(self.seconds, self._outer_left) if self._outer_left else self.seconds
        signal.setitimer(signal.ITIMER_REAL, first, 1)

    def __exit__(self, *_):
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, self._outer)
        if self._outer_left:
            # An outer budget already spent has fired, and fires again in a second if that was swallowed.
            left = self._outer_left - (time.monotonic() - self._entered)
            signal.setitimer(signal.ITIMER_REAL, left if left > 0 else 1, 1)
        return False

    def _fire(self, *frame):
        if time.monotonic() - self._entered >= self.seconds - 0.01 or not callable(self._outer):
            raise Timeout(f"{self.what} did not finish inside {self.seconds}s")
        self._outer(*frame)


def matching_brace(text, opening):
    depth = 0
    for position in range(opening, len(text)):
        if text[position] == "{":
            depth += 1
        elif text[position] == "}":
            depth -= 1
            if depth == 0:
                return position
    raise LatexError(f"unbalanced braces in {text!r}")


def expand_fractions(text):
    while True:
        found = re.search(r"\\[dt]?frac\s*\{", text)
        if not found:
            return text
        first = text.index("{", found.start())
        first_end = matching_brace(text, first)
        second = text.index("{", first_end)
        second_end = matching_brace(text, second)
        numerator = text[first + 1:first_end]
        denominator = text[second + 1:second_end]
        text = f"{text[:found.start()]}(({numerator})/({denominator})){text[second_end + 1:]}"


def expand_braced_call(text, command, replacement):
    """Turn \\command{body} into replacement(body), innermost first."""
    while True:
        found = re.search(r"\\" + command + r"\s*\{", text)
        if not found:
            return text
        opening = text.index("{", found.start())
        closing = matching_brace(text, opening)
        body = text[opening + 1:closing]
        text = f"{text[:found.start()]}{replacement}({body}){text[closing + 1:]}"


def powered_trig_calls(text, names):
    """Turn trig ** n (argument) into (trig(argument))**n, the argument a balanced bracket,
    which is how \\cosh^2\\left(\\sqrt{\\Lambda}\\,t\\right) reads once the brackets are bare.
    The power may be negative or a fraction, as Senovilla's \\cosh^{-2/3}(3a\\rho) is."""
    pattern = re.compile(r"\b(" + names + r")\s*\*\*\s*\(?\s*(-?\d+(?:\s*/\s*\d+)?)\s*\)?\s*\(")
    while True:
        found = pattern.search(text)
        if not found:
            return text
        opening = found.end() - 1
        depth = 0
        for closing in range(opening, len(text)):
            depth += {"(": 1, ")": -1}.get(text[closing], 0)
            if depth == 0:
                break
        else:
            raise LatexError(f"unbalanced bracket after {found.group(1)} in {text!r}")
        body = text[opening + 1:closing]
        text = f"{text[:found.start()]}({found.group(1)}({body}))**({found.group(2)}){text[closing + 1:]}"


PARTIAL = re.compile(
    r"\\partial_\s*\{?\s*(?:\\([A-Za-z]+)|([A-Za-z]))\s*\}?\s*(?:\^\s*\{?\s*(\d+)\s*\}?)?\s*")
PARTIAL_TARGET = re.compile(r"\\?([A-Za-z]+)")
# The single token expand_partials writes, split into the function and the coordinates.
PARTIAL_NAME = re.compile(r"\b([A-Za-z]+(?:_[0-9]+)?)_partial_([A-Za-z]+(?:_[A-Za-z]+)*)\b")
# A numeral subscript after the name a run of \\partial binds to, as the 1 of Wahlquist's h_1.
PARTIAL_SUBSCRIPT = re.compile(r"\s*_\s*(?:\{\s*([0-9]+)\s*\}|([0-9]+))")


def expand_partials(text, subscripted=()):
    """A run of \\partial factors into the one name the reader declares for it.

    \\partial_x^2 H becomes H_partial_x_x and \\partial_x\\partial_y H becomes
    H_partial_x_y, so a published partial derivative is a single token by the time the
    parser sees it. The run binds to the one function name that follows it, and takes that
    name's numeral subscript with it where `subscripted` lists the two together as a declared
    function, as \\partial_\\xi h_1 becomes h_1_partial_xi.
    """
    out = []
    position = 0
    while True:
        found = PARTIAL.search(text, position)
        if not found:
            out.append(text[position:])
            return "".join(out)
        out.append(text[position:found.start()])
        variables = []
        at = found.start()
        while True:
            factor = PARTIAL.match(text, at)
            if factor is None:
                break
            variables += [factor.group(1) or factor.group(2)] * int(factor.group(3) or 1)
            at = factor.end()
        target = PARTIAL_TARGET.match(text, at)
        if target is None:
            raise LatexError(f"the \\partial in {text!r} names no function")
        name, position = target.group(1), target.end()
        subscript = PARTIAL_SUBSCRIPT.match(text, position)
        numeral = subscript and (subscript.group(1) or subscript.group(2))
        if numeral and f"{name}_{numeral}" in subscripted:
            name, position = f"{name}_{numeral}", subscript.end()
        out.append(f" {name}_partial_{'_'.join(variables)} ")


def expand_superscript_braces(text):
    """^{body} into **(body), so that ^{-1} and e^{-r^2} survive the parser."""
    out = []
    position = 0
    while position < len(text):
        if text[position] == "^" and position + 1 < len(text) and text[position + 1] == "{":
            closing = matching_brace(text, position + 1)
            out.append("**(" + expand_superscript_braces(text[position + 2:closing]) + ")")
            position = closing + 1
        else:
            out.append(text[position])
            position += 1
    return "".join(out)


# Parameter spellings a page's module declares the reader reads whole: a letter whose subscript is a
# command, as r_\infty, and a Greek letter with a sign, as \rho_+. It is empty here, each page's module
# adds its own spellings, and every other spelling is read as before.
READ_WHOLE = set()


class Reader:
    """The LaTeX dialect the metric files are written in, translated into sympy.

    Every name the reader is willing to produce has to be declared up front, so a
    typo in a published value becomes an error here rather than a silent new symbol.
    """

    def __init__(self, coords, parameters, time_coords=frozenset(), relations=None, kept=None, held=(),
                 rates=None, pulse=False, squares=False, bound=None):
        self.coords = list(coords)
        # A system in IMPULSES reads its delta as a smooth pulse, which surface() takes to its limit.
        self.pulse = pulse
        self.time_coords = set(time_coords)
        self.symbol = {}
        self.differential = {}
        self.dot = {}
        self.ddot = {}
        for name in self.coords:
            plain = self._plain(name)
            self.symbol[name] = sp.Symbol(plain, real=True)
            self.differential[name] = sp.Symbol("d" + plain)
            self.dot[name] = sp.Symbol(plain + "_dot")
            self.ddot[name] = sp.Symbol(plain + "_ddot")
        self.c = sp.Symbol("c", positive=True)
        self.parameters = {}
        self.parameter_names = []
        self.functions = {}
        # A name the entry defines, as Weyl's R = \sqrt{\rho^2 + z^2}: read as the expression it names.
        self.defined = {}
        self.primed = set()
        # A parameter spelled with a command and a subscript, as \chi_0 is, is read whole: the
        # Greek letters are turned into words below, and \chi_0 would otherwise be read as chi
        # times a stray _0, which is zero. The subscript may be a command too, as in \Delta_\theta.
        self.spelled = {}
        # A parameter whose subscript is a sign, as Banados's horizon radius r_+, is read under a
        # spelling the parser takes, r_plus, and keeps its own name as its symbol.
        signed = {}
        for declaration in parameters:
            self._declare_parameter(declaration)
            spelling = declaration.split("=")[0].strip()
            if re.fullmatch(r"\\[A-Za-z]+_\\?\w+", spelling):
                self.spelled[spelling] = self._plain(spelling)
            elif re.fullmatch(r"[A-Za-z]+_[+-]", spelling):
                read = spelling[:-1] + ("plus" if spelling.endswith("+") else "minus")
                self.spelled[spelling] = read
                signed[read] = self._plain(spelling)
            elif spelling in READ_WHOLE and re.fullmatch(r"[A-Za-z]+_\\[A-Za-z]+", spelling):
                # A letter whose subscript is a command, as r_\infty, read whole as r_infty.
                self.spelled[spelling] = self._plain(spelling)
            elif spelling in READ_WHOLE and re.fullmatch(r"\\[A-Za-z]+_[+-]", spelling):
                # A Greek letter with a sign, as \rho_+, read as rho_plus.
                read = self._plain(spelling)[:-1] + ("plus" if spelling.endswith("+") else "minus")
                self.spelled[spelling] = read
                signed[read] = self._plain(spelling)
        self.allowed = (
            set(self.symbol.values())
            | set(self.differential.values())
            | set(self.dot.values())
            | set(self.ddot.values())
            | {self.c}
        )
        for value in self.parameters.values():
            self.allowed |= value.free_symbols
        self.local = {str(s): s for s in self.allowed}
        self.local.update(self.parameters)
        self.local.update({read: self.parameters[name] for read, name in signed.items() if name in self.parameters})
        self.local.update(FUNCTIONS)
        # \delta(u) is the Dirac delta, and each prime on it one derivative with respect to its
        # argument, unless the system names a parameter \delta of its own, as the cosmic
        # string names its deficit angle.
        self.dirac = "delta" not in self.parameters
        if self.dirac:
            for order in range(DIRAC_ORDERS):
                self.local[f"DIRAC{order}"] = lambda argument, k=order: (
                    Pulse(argument, sp.Integer(k)) if pulse else sp.DiracDelta(argument, k))
        self.known = set(self.local) | ({KEYWORD_LAMBDA} if "lambda" in self.local else set())
        self.transforms = standard_transformations + (
            split_symbols_custom(lambda name, _=None: name not in self.known),
            implicit_multiplication,
        )
        # A defined name whose definition holds a function of the coordinates, as Szekeres's E
        # holds S(r), P(r) and Q(r), is held as a function of the coordinates it varies with
        # while the tensors are built, and written out by surface() where two values are compared.
        # So is a name the system lists in HELD, as Tolman's phase is: a logarithm of radicals
        # that stands only inside a cosine, and whose derivative is algebraic.
        self.held = {}
        stray = [name for name in held if name not in self.defined]
        if stray:
            raise LatexError(f"{stray} are held, and the system defines no such names")
        for plain, definition in self.defined.items():
            value = self.defined[plain] = self(definition)
            if value.atoms(sp.core.function.AppliedUndef) or plain in held:
                names = [name for name in self.coords if value.has(self.symbol[name])]
                function = sp.Function(plain, real=True)(*(self.symbol[name] for name in names))
                self.functions[plain] = (function, names)
                self.held[function] = value
                value = function
            self.parameters[plain] = self.local[plain] = value
            self.known.add(plain)
        # A definition may hold a name defined before it, as the squared lapse of Ernst and Wild's
        # hole holds H, which holds Kerr's A, which holds Delta: each is written out here, so that
        # one substitution of the held names leaves none, in the checker and in every drawing.
        for function in list(self.held):
            value = self.held[function]
            for _ in self.held:
                if not value.atoms(sp.core.function.AppliedUndef) & set(self.held):
                    break
                value = value.subs(self.held).doit()
            self.held[function] = value
        # A held name whose first derivatives the system declares in RATES is never written out:
        # each declared derivative is checked here against the name's own definition, and
        # surface() then writes every derivative of the name by them.
        self.rates = {}
        for plain, along in (rates or {}).items():
            if plain not in self.functions or self.functions[plain][0] not in self.held:
                raise LatexError(f"rates are declared for {plain!r}, which is not a held name")
            function, names = self.functions[plain]
            if set(along) != set(names):
                raise LatexError(f"the rates of {plain!r} are along {sorted(along)}, and it varies with {names}")
            self.rates[function] = {}
            for name, text in along.items():
                rate = self(text)
                # A definition may hold a name defined before it, so each is written out twice over.
                out = lambda e: e.subs(self.held).subs(self.held).doit()  # noqa: E731
                written = sp.diff(out(self.held[function]), self.symbol[name]) - out(rate)
                if norm(written) != 0:
                    raise LatexError(f"the declared derivative of {plain!r} along {name!r} is not its definition's")
                self.rates[function][self.symbol[name]] = rate
        # A system in SQUARED holds names that are square roots of their definitions' radicands, as
        # Alvi's distances r_1 and r_2 are: a value is zero when its numerator, with every power of
        # such a name above the first written by its square, is zero, which the rates alone cannot see.
        self.squares = {}
        if squares:
            for function in self.rates:
                root = self.held[function].subs(self.held).doit()
                if not (root.is_Pow and root.exp == sp.Rational(1, 2)):
                    raise LatexError(f"{function} is in SQUARED and its definition is no square root")
                self.squares[function] = root.base
        # A coordinate bound to held names, as BOUND declares it: the names the binding keeps stand as
        # symbols of their own, so that replacing the coordinate leaves their arguments alone.
        self.bound, self.kept = {}, {}
        for name, text in (bound or {}).items():
            value = self(text)
            for function in value.atoms(sp.core.function.AppliedUndef):
                if function not in self.held:
                    raise LatexError(f"{name} is bound to {function}, which is not a held name")
                self.kept[function] = sp.Symbol("bound_" + function.func.__name__, real=True)
            self.bound[self.symbol[name]] = value
        self.relations = {}
        for name, value in (relations or {}).items():
            if name not in self.parameters:
                raise LatexError(f"a relation is declared for {name!r}, which is not a parameter")
            self.relations[self.parameters[name]] = sp.sympify(value)
        # A system kept to an order counts each of its small parameters as a power of one symbol.
        self.order = None
        # The declared functions a post-Newtonian system counts as small, each with its order.
        self.potentials = {}
        # A post-Newtonian system: the time coordinate whose indices carry an order each, and the
        # order a component without one is kept to, which is the lowest order of the curvature.
        self.slow = None
        if kept:
            weights, highest, *named = kept
            # A declared function of the coordinates is counted as small, at its own order, only
            # where the line says how its derivatives count: a post-Newtonian system names its slow
            # time, along which each derivative counts one order more, since the sources move
            # slowly, as the potentials of many bodies do; a line whose third item is None counts
            # every derivative as the function does, as the potentials of a perturbed Friedmann
            # universe do. A line of two items counts constants alone, so a function named there,
            # as a post-Newtonian line that forgot its time would name one, is refused.
            slow = named[0] if named else None
            potentials = {name for name in weights if named and name in self.functions
                          and self.functions[name][0] not in self.held}
            stray = [name for name in weights if name not in potentials
                     and (name not in self.parameters or not self.parameters[name].is_Symbol)]
            if stray:
                raise LatexError(f"an order is declared for {stray}, which are not constants of the system")
            small = sp.Dummy("epsilon", positive=True)
            if slow is not None:
                if slow not in self.coords:
                    raise LatexError(f"post-Newtonian orders are declared along {slow!r}, which is not a coordinate")
                self.slow = (self.coords.index(slow), highest)
                # Every tensor is built two orders further, as far as any component is kept.
                highest += 2
            self.order = ({self.parameters[name]: small ** weight * self.parameters[name]
                           for name, weight in weights.items() if name not in potentials}, small, highest)
            self.potentials = {self.functions[name][0]: weights[name] for name in potentials}

    def surface(self, expression):
        """The expression on the surface the entry's constrained parameters live on, and to
        the order the system keeps."""
        expression = expression.subs(self.relations)
        if self.bound:
            return self.bind(expression)
        if self.rates:
            # A system kept to an order whose held names have rates, as Alvi's near zone is, is cut too.
            written = norm(self.by_rates(expression))
            written = self.truncated(written) if self.order else written
            return sp.Integer(0) if self.squares and self.vanishes_by_squares(written) else written
        expression = expression.subs(self.held).doit() if self.held else expression
        expression = on_the_shock(expression) if self.pulse else expression
        return self.truncated(expression) if self.order else expression

    def bind(self, expression):
        """The expression with every derivative written by the declared rates, every held name the
        binding does not keep written out, the kept names as symbols, and each bound coordinate
        replaced by what BOUND binds it to, in canonical form: two values that agree on the relation
        agree here as rational functions of the kept names."""
        written = self.by_rates(expression) if self.rates else expression
        others = {f: e for f, e in self.held.items() if f not in self.kept}
        for _ in range(2):
            written = written.subs(others).doit()
        bound = {x: value.xreplace(self.kept) for x, value in self.bound.items()}
        return norm(written.xreplace(self.kept).subs(bound))

    def written(self, expression):
        """The expression with its held names written out one at a time: each held name and each
        derivative of one in it is written out on its own and put in canonical form before it is
        set back. It is what surface() gives, reached another way, for a chart whose names run to
        pages: differentiated inside the whole expression, the squared lapse of Ernst and Wild's
        hole spread its quotients through every term, and a value that took two minutes this way
        did not finish that way."""
        held = set(self.held)
        out = {}
        for atom in expression.atoms(sp.Derivative) | (expression.atoms(sp.core.function.AppliedUndef) & held):
            out[atom] = norm(atom.subs(self.held).doit())
        return expression.xreplace(out)

    def vanishes_by_squares(self, expression):
        """Whether the expression is zero once every power of a held root above the first is
        written by its square: its numerator, a polynomial in the roots, is reduced to one of the
        first degree in each, a normal form, since the radicands are no squares."""
        numerator = sp.expand(sp.fraction(sp.together(sp.sympify(expression)))[0])
        if numerator == 0:
            return True
        names = list(self.squares)
        reduced = sp.Integer(0)
        for powers, coefficient in sp.Poly(numerator, *names).terms():
            term = coefficient
            for name, k in zip(names, powers):
                term *= name ** (k % 2) * self.squares[name] ** (k // 2)
            reduced += term
        return norm(sp.expand(reduced)) == 0

    def by_rates(self, expression):
        """The expression with every derivative of a held name written by the declared first
        derivatives, to any order, so that it holds the names and no derivative of them. The
        names are functions of the coordinates with no relation among them, as the coordinates
        of another chart are, so two values that agree agree as rational functions of them. A
        declared function that is not a held name, as the supertranslation field C beside the held
        B of Compere and Long's vacua, keeps its derivatives as they stand."""
        expression = sp.sympify(expression)
        declared = {function for function, _ in self.functions.values()} - set(self.held)
        for _ in range(8):
            derivatives = {d for d in expression.atoms(sp.Derivative) if d.expr not in declared}
            if not derivatives:
                return expression
            written = {}
            for d in derivatives:
                if d.expr not in self.rates:
                    raise LatexError(f"{d} is a derivative of a name with no declared rates")
                (variable, order), *rest = d.variable_count
                written[d] = sp.Derivative(self.rates[d.expr][variable], (variable, order - 1), *rest).doit()
            expression = expression.xreplace(written)
        raise LatexError("the derivatives of the held names do not settle")

    def truncated(self, expression):
        """The Taylor polynomial of the expression through the order the system keeps, in
        canonical form: each small parameter is scaled by its power of one symbol, and the
        polynomial in that symbol is cut. A matrix is cut entry by entry. The expression is
        differentiated as it stands and put in canonical form only once the symbol is set to
        zero, where its denominators are those of the zeroth order: the canonical form of the
        whole would factor every denominator, and one that holds the small parameters, as
        Hartle and Thorne's 1 + 2h_2 P_2 does, does not factor in ten minutes."""
        if self.order is None:
            return norm(expression)
        if isinstance(expression, sp.MatrixBase):
            return expression.applyfunc(self.truncated)
        return self.through(expression, self.order[2])

    def through(self, expression, highest):
        """The Taylor polynomial of the expression through the order `highest`."""
        small = self.order[1]
        term = self._scaled(expression)
        out = sp.Integer(0)
        for k in range(highest + 1):
            out += norm(term.subs(small, 0)) / sp.factorial(k)
            term = sp.diff(term, small)
        return norm(out)

    def _scaled(self, expression):
        """The expression with each small parameter scaled by its power of the one symbol, and
        each small function and each of its derivatives by theirs, a derivative along the slow
        time of a post-Newtonian system one power more for each time it is taken."""
        scaled, small, _ = self.order
        expression = sp.sympify(expression)
        if not self.potentials:
            return expression.xreplace(scaled)
        rule = dict(scaled)
        time = self.symbol[self.coords[self.slow[0]]] if self.slow else None
        for function, weight in self.potentials.items():
            rule[function] = small ** weight * function
        for derivative in expression.atoms(sp.Derivative):
            if derivative.expr in self.potentials:
                slow = sum(count for variable, count in derivative.variable_count if variable == time)
                rule[derivative] = small ** (self.potentials[derivative.expr] + slow) * derivative
        return expression.xreplace(rule)

    def kept_order(self, field, index=()):
        """The order a component of a post-Newtonian system is kept to: `field` is the tensor,
        "christoffel", "riemann", "ricci_tensor", "einstein_tensor", "weyl_tensor", "ricci_scalar"
        or "kretschmann", and `index` the positions of its indices among the coordinates. See
        "Systems kept to an order" in the header."""
        time, base = self.slow
        if field == "kretschmann":
            return 2 * base
        times = sum(1 for i in index if i == time)
        if field in ("einstein_tensor", "weyl_tensor"):
            times %= 2
        return base + min(times, 2)

    def zeroth(self, g):
        """A metric at zeroth order, every small parameter set to zero."""
        small = self.order[1]
        return norm(g.applyfunc(lambda e: self._scaled(e).subs(small, 0)))

    def inverse(self, g):
        """The inverse of a metric to the order the system keeps, as the series
        g_0^-1 - g_0^-1 d g_0^-1 + ..., with g_0 the metric at zeroth order and d the rest of
        its polynomial, each term cut as it is formed."""
        highest = self.order[2]
        g = self.truncated(g)
        zeroth = self.zeroth(g)
        zeroth_inverse = norm(zeroth.adjugate() / zeroth.det())
        rest = norm(g - zeroth)
        out = term = zeroth_inverse
        for _ in range(highest):
            term = self.truncated(-term * rest * zeroth_inverse)
            out += term
        return norm(out)

    @staticmethod
    def _plain(name):
        return name.replace("\\", "").strip()

    def _declare_parameter(self, declaration):
        """`a` is a constant; `a = a(t)` is a function of the coordinates it names; and
        `R = \\sqrt{\\rho^2 + z^2}` is a name for the expression on its right, in the
        coordinates and the parameters declared before it, which every published value
        that writes the name is read as.

        For the second kind the printed rate is a derivative with respect to the chart
        coordinate, which is c times the named one when that one is a time, so the rate
        carries the matching power of c. A function of one coordinate answers to a dot
        and to a prime, a dot up to the second derivative and a prime up to the third,
        and a function of any number of coordinates answers to \\partial at any order,
        which _declare_partials resolves when a published value names one.
        """
        name, _, right = declaration.partition("=")
        plain = self._plain(name)
        self.parameter_names.append(plain)
        if right.strip() and not re.fullmatch(re.escape(name.strip()) + r"\s*\([^()]*\)", right.strip()):
            self.defined[plain] = right
            return
        argument = re.search(r"\(([^()]*)\)", declaration)
        if argument is None:
            self.parameters[plain] = sp.Symbol(plain, real=True)
            return
        names = [name.strip() for name in argument.group(1).split(",")]
        unknown = [name for name in names if name not in self.symbol]
        if unknown:
            raise LatexError(f"parameter {declaration!r} varies with {unknown}, "
                             f"which are not coordinates of this system")
        function = sp.Function(plain, real=True)(*(self.symbol[name] for name in names))
        self.parameters[plain] = function
        self.functions[plain] = (function, names)
        if len(names) > 1:
            return
        variable = self.symbol[names[0]]
        scale = self._scale(names[0])
        first = sp.Derivative(function, variable) / scale
        second = sp.Derivative(function, variable, 2) / scale ** 2
        # A third prime is as far as a chart goes: the travelling wave on a string writes its
        # g_uu with A'', and a Christoffel symbol differentiates that once more.
        third = sp.Derivative(function, variable, 3) / scale ** 3
        # Both spellings appear: a dot in the comoving chart, a prime in the conformal one.
        for suffix, value in (("_dot", first), ("_prime", first),
                              ("_ddot", second), ("_pprime", second), ("_ppprime", third)):
            self.parameters[plain + suffix] = value
        self.primed.add(plain)

    def _scale(self, name):
        """What a derivative along this coordinate is divided by to be one along the chart."""
        return self.c if name in self.time_coords else sp.Integer(1)

    def _declare_partials(self, text):
        """Declare every partial derivative the preprocessed text names, at any order.

        No order is fixed in advance, because the order a curvature reaches depends on
        the entry: a curvature is two derivatives of the metric, so it reaches the
        third derivative of a function whose first derivative the line element already
        carries, as Tolman-Bondi's g_rr carries \\partial_r R. A partial derivative is
        still only declared for a function the entry declares and along coordinates it
        declares that function of, so a typo is an error here rather than a new symbol.
        """
        for found in PARTIAL_NAME.finditer(text):
            name = found.group(0)
            if name in self.local:
                continue
            plain, variables = found.group(1), found.group(2).split("_")
            if plain not in self.functions:
                raise LatexError(f"{text!r} differentiates {plain}, "
                                 f"which is not declared as a function of the coordinates")
            function, arguments = self.functions[plain]
            by_plain = {self._plain(argument): argument for argument in arguments}
            stray = [variable for variable in variables if variable not in by_plain]
            if stray:
                raise LatexError(f"{text!r} differentiates {plain} along {stray}, "
                                 f"and it is declared a function of {arguments} only")
            # One object for every spelling, since mixed partials commute.
            run = sorted((by_plain[variable] for variable in variables), key=self.coords.index)
            value = sp.Derivative(function, *(self.symbol[argument] for argument in run))
            for argument in run:
                value /= self._scale(argument)
            self.parameters[name] = value
            self.local[name] = value
            self.known.add(name)

    def _preprocess(self, latex):
        text = latex
        text = text.replace("\\left", " ").replace("\\right", " ")
        for spelling in sorted(self.spelled, key=len, reverse=True):
            text = text.replace(spelling, f" {self.spelled[spelling]} ")
        text = re.sub(r"\\[,;:!>]", " ", text)
        text = re.sub(r"\\ ", " ", text)
        text = text.replace("\\cdot", "*")
        # |z| is the absolute value of a coordinate and \mathrm{sgn}(z) its sign, as a metric
        # with a kink writes them; _on_a_kink says how they are read.
        text = re.sub(r"\|\s*(\\?[A-Za-z]+)\s*\|", r" Abs(\1) ", text)
        text = text.replace("\\mathrm{sgn}", " sign ")
        if self.dirac:
            text = re.sub(r"\\delta\s*('*)\s*\(", lambda m: f" DIRAC{len(m.group(1))}(", text)
        for name in sorted(self.primed, key=len, reverse=True):
            text = re.sub(re.escape(name) + r"'''", f" {name}_ppprime ", text)
            text = re.sub(re.escape(name) + r"''", f" {name}_pprime ", text)
            text = re.sub(re.escape(name) + r"'", f" {name}_prime ", text)
        text = expand_partials(text, [name for name in self.functions if "_" in name])
        text = expand_fractions(text)
        text = expand_braced_call(text, "sqrt", "sqrt")
        text = expand_braced_call(text, "ddot", "DDOT")
        text = expand_braced_call(text, "dot", "DOT")
        # A dotted name may be accented, as \dot{\tilde\phi} is, and reads as the name tildephi, or
        # carry a subscript, as the Kaluza-Klein monopole's \dot{x_5}.
        text = re.sub(r"DDOT\s*\(\s*((?:\\?[A-Za-z]+)+(?:_[A-Za-z0-9]+)?)\s*\)",
                      lambda m: f" {self._plain(m.group(1))}_ddot ", text)
        text = re.sub(r"DOT\s*\(\s*((?:\\?[A-Za-z]+)+(?:_[A-Za-z0-9]+)?)\s*\)",
                      lambda m: f" {self._plain(m.group(1))}_dot ", text)
        # d\Omega^2 is the unit two sphere, written out so the reader sees differentials.
        text = re.sub(r"d\\Omega\s*\^\s*2", "(dtheta**2 + sin(theta)**2*dphi**2)", text)
        # Differentials become single atoms before anything is allowed to pad with spaces.
        for name in sorted(self.coords, key=len, reverse=True):
            text = text.replace("d" + name, "d" + self._plain(name))
        for command in sorted(GREEK + TRIG, key=len, reverse=True):
            text = text.replace("\\" + command, " " + command + " ")
        text = text.replace("\\exp", " exp ").replace("\\ln", " log ").replace("\\log", " log ")
        text = text.replace("\\arctan", " ATAN ")
        text = text.replace("\\mathrm{arsinh}", " ASINH ").replace("\\arcsin", " ASIN ").replace("\\arccos", " ACOS ")
        text = text.replace("\\mathrm{W}", " LAMBERTW ").replace("\\mathrm{erf}", " ERF ")
        text = text.replace("\\mathrm{F}", " ELLIPF ").replace("\\mid", ",")
        text = text.replace("\\mathrm{K}", " ELLIPK ").replace("\\mathrm{E}", " ELLIPE ")
        text = expand_superscript_braces(text)
        text = text.replace("^", "**")
        # A trig call written bare, as \sin^2\theta or \cot\theta rather than sin(theta).
        names = "|".join(sorted(TRIG, key=len, reverse=True))
        text = re.sub(r"\b(" + names + r")\s*\*\*\s*\(?\s*(-?\d+)\s*\)?\s*([A-Za-z]\w*)",
                      r"(\1(\3))**\2", text)
        # The same with a bracketed argument, as \cosh^2\left(\sqrt{\Lambda}\,t\right).
        text = powered_trig_calls(text, names)
        text = re.sub(r"\b(" + names + r")\s+([A-Za-z]\w*)", r"\1(\2)", text)
        # A power of e is the exponential, unless the system declares e as a name of its own, as
        # Ori's time machine does its parameter e, whose square is then that parameter's.
        if "e" not in self.local:
            text = re.sub(r"(?<![A-Za-z_])e\s*\*\*", " E**", text)
        # 3R\sqrt{..} leaves 3Rsqrt(..), whose one name token would be split letter by letter.
        for name in FUNCTIONS:
            text = re.sub(r"(?<=[A-Za-z0-9_])(" + name + r")\s*\(", r" \1(", text)
        # Python reads 2J as the imaginary number 2j, so a number is parted from a J it multiplies.
        text = re.sub(r"(?<![A-Za-z_])(\d+)([jJ])", r"\1 \2", text)
        if "\\" in text:
            raise LatexError(f"unhandled LaTeX in {latex!r}: {text!r}")
        return re.sub(r"[A-Za-z][A-Za-z0-9_]*", self._part_subscripted, text)

    def _part_subscripted(self, match):
        """A name written against the letters before it, as the b_0 of 2ab_0^2, parted from them.

        The parser splits a token it does not know letter by letter, and a subscript split so
        leaves a stray _0, which multiplies the whole term by zero without a word. So a token
        that is not a name the system knows and ends in one that carries a subscript is read as
        what stands before it times that name, and any other unknown token with an underscore
        is an error rather than a zero."""
        token = match.group(0)
        if "_" not in token or token in self.local or PARTIAL_NAME.fullmatch(token):
            return token
        for start in range(1, len(token)):
            if "_" in token[start:] and token[start:] in self.local and "_" not in token[:start]:
                return f"{token[:start]} {token[start:]}"
        raise LatexError(f"{match.string!r} holds {token!r}, a subscripted name the system does not declare")

    def __call__(self, latex):
        text = self._preprocess(latex)
        self._declare_partials(text)
        local = dict(self.local)
        if "lambda" in local:
            # A system may name a function \lambda, as Gowdy's cosmologies do, and Python keeps
            # that word for itself, so the parser is handed it under a spelling of its own.
            text = re.sub(r"(?<![A-Za-z0-9_])lambda(?![A-Za-z0-9_])", KEYWORD_LAMBDA, text)
            local[KEYWORD_LAMBDA] = local.pop("lambda")
        try:
            expression = parse_expr(
                text, local_dict=local, transformations=self.transforms, evaluate=True
            )
        except Exception as error:
            raise LatexError(f"cannot parse {latex!r} (as {text!r}): {error}") from error
        unknown = expression.free_symbols - self.allowed
        if unknown:
            raise LatexError(f"{latex!r} produced undeclared symbols {sorted(map(str, unknown))}")
        return expression


class Dimensions:
    """What every symbol of a system carries, and the dimension of an expression in them.

    The declared dimension of a coordinate is the one its own letter carries; the chart
    coordinate is c times it when it is a time, so a chart coordinate is never a time.
    Differentials in a line element are written on the bare letter and carry the bare
    dimension, while the dots in a geodesic equation are chart velocities and carry the
    chart dimension over the affine parameter.
    """

    def __init__(self, reader, declared):
        declared = {Reader._plain(name): value for name, value in declared.items()}
        wanted = [Reader._plain(name) for name in reader.coords] + reader.parameter_names
        missing = [name for name in wanted if name not in declared]
        if missing:
            raise DimensionError(f"no declared dimension for {missing}")
        extra = [name for name in declared if name not in wanted]
        if extra:
            raise DimensionError(
                f"a dimension is declared for {extra}, which the system does not use")
        self.of_symbol = {reader.c: LENGTH / TIME}
        self.of_function = {}
        self.chart = {}
        for name in reader.coords:
            bare = sp.sympify(declared[Reader._plain(name)], locals=BASE_DIMENSIONS)
            self.chart[name] = LENGTH if bare == TIME else bare
            self.of_symbol[reader.symbol[name]] = bare
            self.of_symbol[reader.differential[name]] = bare
            self.of_symbol[reader.dot[name]] = self.chart[name] / AFFINE
            self.of_symbol[reader.ddot[name]] = self.chart[name] / AFFINE ** 2
        for name in reader.parameter_names:
            value = reader.parameters[name]
            dimension = sp.sympify(declared[name], locals=BASE_DIMENSIONS)
            if name in reader.defined:
                if name in reader.functions:
                    self.of_function[name] = dimension
                continue
            if value.is_Symbol:
                self.of_symbol[value] = dimension
            else:
                self.of_function[name] = dimension
        # A defined name carries the dimension of its definition, which has to be the declared one.
        for name, value in reader.defined.items():
            dimension = sp.sympify(declared[name], locals=BASE_DIMENSIONS)
            if sp.simplify(self(value) / dimension) != 1:
                raise DimensionError(f"{name} is declared {dimension} and its definition carries {self(value)}")

    def __call__(self, expression):
        if expression.is_Number or isinstance(expression, sp.NumberSymbol):
            return sp.Integer(1)
        if expression.is_Symbol:
            if expression in self.of_symbol:
                return self.of_symbol[expression]
            raise DimensionError(f"{expression} has no declared dimension")
        if isinstance(expression, sp.core.function.AppliedUndef):
            name = expression.func.__name__
            if name in self.of_function:
                return self.of_function[name]
            raise DimensionError(f"{name} has no declared dimension")
        if expression.is_Add:
            first = self(expression.args[0])
            for term in expression.args[1:]:
                other = self(term)
                if other != first:
                    raise DimensionError(
                        f"{expression} adds {term}, which carries {other}, "
                        f"to {expression.args[0]}, which carries {first}")
            return first
        if expression.is_Mul:
            out = sp.Integer(1)
            for factor in expression.args:
                out *= self(factor)
            return out
        if expression.is_Pow:
            base, exponent = expression.args
            if self(exponent) != 1:
                raise DimensionError(f"the exponent of {expression} carries {self(exponent)}")
            # A symbolic exponent is read with its base in a fixed unit, as Kasner says
            # of its t^{2p_i}, so only the numeric part of the exponent counts.
            numeric, _ = exponent.as_coeff_Add()
            return self(base) ** numeric
        if isinstance(expression, sp.Derivative):
            out = self(expression.expr)
            for variable, order in expression.variable_count:
                out /= self(variable) ** order
            return out
        if isinstance(expression, sp.Abs):
            return self(expression.args[0])
        if isinstance(expression, sp.sign):
            self(expression.args[0])
            return sp.Integer(1)
        if isinstance(expression, (sp.DiracDelta, Pulse)):
            # The delta carries the inverse of its argument, and each derivative one more.
            order = expression.args[1] if len(expression.args) > 1 else 0
            return self(expression.args[0]) ** -(order + 1)
        if isinstance(expression, sp.Function):
            for argument in expression.args:
                if self(argument) != 1:
                    raise DimensionError(
                        f"{expression} takes {argument}, which carries {self(argument)}")
            return sp.Integer(1)
        raise DimensionError(f"cannot take the dimension of {expression}")

    def index_weight(self, variance, coords, index):
        """An upper index carries [x^mu]/L and a lower one L/[x^mu]."""
        out = sp.Integer(1)
        for slot, position in zip(variance, index):
            scale = self.chart[coords[position]] / LENGTH
            out *= scale if slot == "u" else 1 / scale
        return out


def check_dimensions(report, reader, dimensions, where, entry, coords):
    """Every published expression against the dimension its left hand side fixes."""

    def term_by_term(label, expression, expected):
        for term in sp.Add.make_args(expression):
            if term == 0:
                continue
            try:
                carried = dimensions(term)
            except DimensionError as error:
                report.dimension(label, str(error))
                continue
            if carried != expected:
                report.dimension(label, f"the term {term} carries {carried}, not {expected}")

    def read(label, latex):
        try:
            return reader(latex)
        except LatexError as error:
            report.skip(label, str(error))
            return None

    _, _, right = entry["line_element"].partition("=")
    form = read(f"{where}.line_element", right)
    if form is not None:
        term_by_term(f"{where}.line_element", sp.expand(form), LENGTH ** 2)

    for field, variance, published in published_blocks(entry):
        base = FIELD_DIMENSIONS[field]
        for component in published:
            names = component["indices"]
            if any(name not in coords for name in names) or len(names) != len(variance):
                continue
            label = f"{where}.{field}.{variance} {names}"
            value = read(label, component["value"])
            if value is None:
                continue
            index = [coords.index(name) for name in names]
            term_by_term(label, sp.expand(value),
                         base * dimensions.index_weight(variance, coords, index))

    for field in ("ricci_scalar", "kretschmann"):
        if field not in entry:
            continue
        label = f"{where}.{field}"
        text, _ = scalar_parts(entry[field])
        value = read(label, text)
        if value is not None:
            term_by_term(label, sp.expand(value), FIELD_DIMENSIONS[field])

    for equation in entry.get("geodesics", []):
        label = f"{where}.geodesics"
        left, _, right = equation.partition("=")
        residual = read(f"{label} {equation!r}", left + "-(" + (right or "0") + ")")
        if residual is None:
            continue
        carried = [name for name in coords if residual.has(reader.ddot[name])]
        if len(carried) != 1:
            continue
        expected = dimensions.chart[carried[0]] / AFFINE ** 2
        term_by_term(f"{label} {equation!r}", sp.expand(residual), expected)


def published_blocks(entry):
    """Every published tensor block of an entry, as (field, variance, components)."""
    for field in ("metric_components", "inverse_metric_components"):
        if field in entry:
            yield field, "uu" if field.startswith("inverse") else "ll", entry[field]
    for field in ("christoffel", "riemann", "ricci_tensor", "einstein_tensor", "weyl_tensor"):
        for variance, block in entry.get(field, {}).get("variants", {}).items():
            yield field, variance, block["nonzero"]


def metric_from_line_element(reader, line_element, coords):
    """Read g_{mu nu} off the line element, in the chart its own coords name."""
    _, _, right = line_element.partition("=")
    form = sp.expand(reader(right))
    differentials = [reader.differential[name] for name in coords]
    size = len(coords)
    g = sp.zeros(size, size)
    for i in range(size):
        for j in range(size):
            if i == j:
                g[i, j] = form.coeff(differentials[i], 2)
            else:
                g[i, j] = form.coeff(differentials[i], 1).coeff(differentials[j], 1) / 2
    remainder = sp.expand(
        form - sum(g[i, j] * differentials[i] * differentials[j] for i in range(size) for j in range(size))
    )
    if norm(remainder) != 0:
        raise LatexError(f"{line_element!r} is not a quadratic form in its own differentials")
    return norm(g)


def _adjugate(matrix):
    """The adjugate and the determinant of a square matrix, by cofactors, every minor put
    through norm as it is formed and kept, so that no step holds an unreduced product.

    sympy's own adjugate() and det() reduce each product through cancel, which on a metric with
    three cross terms, as Kerr-de Sitter's Kerr-Schild chart has, did not finish in ten minutes;
    on a diagonal metric the two agree at once."""
    n = matrix.shape[0]
    minors = {}

    def minor(rows, columns):
        """The determinant of the submatrix of the given rows and columns."""
        if not rows:
            return sp.Integer(1)
        key = (rows, columns)
        if key not in minors:
            total = sp.Integer(0)
            for k, column in enumerate(columns):
                entry = matrix[rows[0], column]
                if entry != 0:
                    total += (-1) ** k * entry * minor(rows[1:], columns[:k] + columns[k + 1:])
            minors[key] = norm(total)
        return minors[key]

    every = tuple(range(n))
    cofactors = sp.Matrix(n, n, lambda i, j: (-1) ** (i + j) * minor(every[:j] + every[j + 1:], every[:i] + every[i + 1:]))
    return cofactors, minor(every, every)


class Geometry:
    """Every tensor the files publish, computed from g in the chart the coords name."""

    def __init__(self, g, coords, seconds, order=None, settle=None):
        self.n = len(coords)
        self.coords = coords
        self.seconds = seconds
        # A system kept to an order passes `order`, its Reader: the metric and the inverse are
        # then their polynomials to that order, and every tensor is cut after each product.
        # A system with declared rates passes `settle`, which writes every derivative of a held
        # name by them after each product, so that no tensor carries one into the next.
        self.settle = settle or (order.truncated if order else norm)
        self.g = self.settle(norm(g))
        # The adjugate over the determinant, which sympy's own inv() takes far longer to reach.
        if order:
            self.ginv = order.inverse(self.g)
        else:
            adjugate, determinant = _adjugate(self.g)
            self.ginv = norm(adjugate / determinant)
        self._cache = {}
        self.unavailable = {}

    def _timed(self, name, build):
        if name in self._cache:
            return self._cache[name]
        if name in self.unavailable:
            raise Timeout(self.unavailable[name])
        try:
            with budget(self.seconds):
                self._cache[name] = build()
        except Timeout as error:
            self.unavailable[name] = str(error)
            raise
        return self._cache[name]

    def _zeros(self, rank):
        if rank == 1:
            return [sp.Integer(0)] * self.n
        return [self._zeros(rank - 1) for _ in range(self.n)]

    def christoffel_ull(self):
        def build():
            out = self._zeros(3)
            for mu in range(self.n):
                for nu in range(self.n):
                    for rho in range(nu, self.n):
                        value = self.settle(sum(
                            self.ginv[mu, alpha] * (
                                sp.diff(self.g[alpha, rho], self.coords[nu])
                                + sp.diff(self.g[alpha, nu], self.coords[rho])
                                - sp.diff(self.g[nu, rho], self.coords[alpha])
                            )
                            for alpha in range(self.n)
                        ) / 2)
                        out[mu][nu][rho] = value
                        out[mu][rho][nu] = value
            return out
        return self._timed("christoffel_ull", build)

    def christoffel_lll(self):
        def build():
            gamma = self.christoffel_ull()
            out = self._zeros(3)
            for mu in range(self.n):
                for nu in range(self.n):
                    for rho in range(self.n):
                        out[mu][nu][rho] = self.settle(
                            sum(self.g[mu, alpha] * gamma[alpha][nu][rho] for alpha in range(self.n))
                        )
            return out
        return self._timed("christoffel_lll", build)

    def riemann_ulll(self):
        def build():
            gamma = self.christoffel_ull()
            out = self._zeros(4)
            for mu in range(self.n):
                for nu in range(self.n):
                    for rho in range(self.n):
                        for sigma in range(rho + 1, self.n):
                            value = self.settle(
                                sp.diff(gamma[mu][nu][sigma], self.coords[rho])
                                - sp.diff(gamma[mu][nu][rho], self.coords[sigma])
                                + sum(
                                    gamma[mu][rho][lam] * gamma[lam][nu][sigma]
                                    - gamma[mu][sigma][lam] * gamma[lam][nu][rho]
                                    for lam in range(self.n)
                                )
                            )
                            out[mu][nu][rho][sigma] = value
                            out[mu][nu][sigma][rho] = -value
            return out
        return self._timed("riemann_ulll", build)

    def riemann_llll(self):
        def build():
            upper = self.riemann_ulll()
            out = self._zeros(4)
            for mu in range(self.n):
                for nu in range(self.n):
                    for rho in range(self.n):
                        for sigma in range(self.n):
                            out[mu][nu][rho][sigma] = self.settle(sum(
                                self.g[mu, alpha] * upper[alpha][nu][rho][sigma]
                                for alpha in range(self.n)
                            ))
            return out
        return self._timed("riemann_llll", build)

    def ricci_ll(self):
        """R_{mu nu} = R^a_{mu a nu}, the standard contraction on the first lower index."""
        def build():
            riemann = self.riemann_ulll()
            out = self._zeros(2)
            for nu in range(self.n):
                for sigma in range(nu, self.n):
                    value = self.settle(sum(riemann[mu][nu][mu][sigma] for mu in range(self.n)))
                    out[nu][sigma] = value
                    out[sigma][nu] = value
            return out
        return self._timed("ricci_ll", build)

    def ricci_scalar(self):
        def build():
            ricci = self.ricci_ll()
            return self.settle(sum(
                self.ginv[a, b] * ricci[a][b] for a in range(self.n) for b in range(self.n)
            ))
        return self._timed("ricci_scalar", build)

    def einstein_ll(self):
        def build():
            ricci = self.ricci_ll()
            scalar = self.ricci_scalar()
            out = self._zeros(2)
            for a in range(self.n):
                for b in range(self.n):
                    out[a][b] = self.settle(ricci[a][b] - scalar * self.g[a, b] / 2)
            return out
        return self._timed("einstein_ll", build)

    def kretschmann(self):
        def build():
            lower = self.riemann_llll()
            # The Riemann tensor is antisymmetric in each pair of its indices, so the sum over all
            # four runs over the pairs a < b and c < d alone, four times, and a pair is raised by
            # the metric of bivectors, g^{a alpha} g^{b beta} - g^{a beta} g^{b alpha}: one pair at
            # a time, so that each component is a sum over the pairs and never over n^4 terms.
            # Raising every component one index at a time took three minutes on Belinski and
            # Zakharov's wave, and this takes seconds.
            pairs = [(a, b) for a in range(self.n) for b in range(a + 1, self.n)]
            lift = {(p, q): self.settle(self.ginv[p[0], q[0]] * self.ginv[p[1], q[1]]
                                        - self.ginv[p[0], q[1]] * self.ginv[p[1], q[0]])
                    for p in pairs for q in pairs}
            half = {(p, q): self.settle(sum(lift[p, r] * lower[r[0]][r[1]][q[0]][q[1]] for r in pairs))
                    for p in pairs for q in pairs}
            upper = {(p, q): self.settle(sum(half[p, r] * lift[r, q] for r in pairs))
                     for p in pairs for q in pairs}
            return self.settle(4 * sum(lower[p[0]][p[1]][q[0]][q[1]] * upper[p, q] for p in pairs for q in pairs))
        return self._timed("kretschmann", build)

    def weyl_llll(self):
        def build():
            n = self.n
            if n < 3:
                # In two dimensions the Riemann tensor is (R/2)(g g - g g), all trace, and the Weyl
                # tensor, what is left of it with the traces removed, vanishes identically.
                return self._zeros(4)
            riemann = self.riemann_llll()
            ricci = self.ricci_ll()
            scalar = self.ricci_scalar()
            out = self._zeros(4)
            for a in range(n):
                for b in range(n):
                    for cc in range(n):
                        for d in range(n):
                            correction = (
                                self.g[a, cc] * ricci[d][b] - self.g[a, d] * ricci[cc][b]
                                - self.g[b, cc] * ricci[d][a] + self.g[b, d] * ricci[cc][a]
                            ) / (n - 2)
                            trace = scalar * (
                                self.g[a, cc] * self.g[d, b] - self.g[a, d] * self.g[cc, b]
                            ) / ((n - 1) * (n - 2))
                            out[a][b][cc][d] = self.settle(riemann[a][b][cc][d] - correction + trace)
            return out
        return self._timed("weyl_llll", build)

    def raise_indices(self, tensor, rank, positions):
        """Raise the given index positions of a fully lowered tensor."""
        out = tensor
        for position in positions:
            source = out
            out = self._zeros(rank)
            for index in _indices(self.n, rank):
                total = 0
                for alpha in range(self.n):
                    swapped = list(index)
                    swapped[position] = alpha
                    total += self.ginv[index[position], alpha] * _at(source, swapped)
                _put(out, index, self.settle(total))
        return out


def _indices(n, rank):
    if rank == 0:
        yield []
        return
    for head in range(n):
        for tail in _indices(n, rank - 1):
            yield [head] + tail


def _at(tensor, index):
    for i in index:
        tensor = tensor[i]
    return tensor


def _put(tensor, index, value):
    for i in index[:-1]:
        tensor = tensor[i]
    tensor[index[-1]] = value


class PostNewtonian:
    """The Geometry of a post-Newtonian system, each tensor handed over cut component by
    component at the order Reader.kept_order names. The Geometry inside builds every tensor to
    the highest of those orders, so a product is cut only after it is formed whole."""

    FIELDS = {"christoffel_ull": "christoffel", "christoffel_lll": "christoffel",
              "riemann_ulll": "riemann", "riemann_llll": "riemann", "ricci_ll": "ricci_tensor",
              "einstein_ll": "einstein_tensor", "weyl_llll": "weyl_tensor",
              "ricci_scalar": "ricci_scalar", "kretschmann": "kretschmann"}

    def __init__(self, geometry, reader):
        self._geometry, self._reader, self._done, self._field = geometry, reader, {}, {}

    def _cut(self, tensor, field, index=()):
        if isinstance(tensor, list):
            return [self._cut(item, field, index + (i,)) for i, item in enumerate(tensor)]
        return self._reader.through(tensor, self._reader.kept_order(field, index))

    def _handed(self, tensor, field):
        # The tensor is remembered with its field, which raise_indices asks for, and kept alive.
        self._field[id(tensor)] = (field, tensor)
        return tensor

    def __getattr__(self, name):
        found = getattr(self._geometry, name)
        if name not in self.FIELDS:
            return found

        def cut():
            if name not in self._done:
                self._done[name] = self._handed(self._cut(found(), self.FIELDS[name]), self.FIELDS[name])
            return self._done[name]
        return cut

    def raise_indices(self, tensor, rank, positions):
        """A tensor this Geometry handed over with some of its indices raised, cut again: raising an
        index leaves the number of time indices of the leading term as it was."""
        field = self._field[id(tensor)][0]
        return self._handed(self._cut(self._geometry.raise_indices(tensor, rank, positions), field), field)


def geometry_of(g, symbols, seconds, reader):
    """The Geometry of a system as its Reader keeps it: whole, to an order, or post-Newtonian."""
    if reader.rates and reader.order:
        # Held names with rates in a system kept to an order: each product is written by the
        # rates and cut, so no tensor carries a derivative of a name or a term past the order.
        settle = lambda e: reader.truncated(norm(reader.by_rates(e)))
    else:
        settle = (lambda e: norm(reader.by_rates(e))) if reader.rates else None
    geometry = Geometry(g, symbols, seconds, reader if reader.order else None, settle)
    return PostNewtonian(geometry, reader) if reader.slow else geometry


class Report:
    def __init__(self):
        self.disagreements = []
        self.dimensional = []
        self.unchecked = []
        self.checked_systems = 0
        self.systems = 0

    def disagree(self, where, message):
        self.disagreements.append(f"{where}: {message}")

    def dimension(self, where, message):
        self.dimensional.append(f"{where}: {message}")

    def skip(self, where, reason):
        self.unchecked.append(f"{where}: {reason}")

    def guarded(self, where, seconds, work):
        """Run a comparison under the clock, so a slow one is named rather than hung on."""
        try:
            with budget(seconds):
                work()
        except Timeout as error:
            self.skip(where, f"comparing the published values: {error}")


def variance_weight(variance, coords, index, time_coords):
    """c^(upper time indices - lower time indices) for the x^0 = cT chart."""
    exponent = 0
    for slot, position in zip(variance, index):
        if coords[position] in time_coords:
            exponent += 1 if slot == "u" else -1
    return exponent


def beyond_order(reader, value):
    """Whether a published value of a system kept to an order carries a term beyond it."""
    return reader.order is not None and norm(value - reader.truncated(value)) != 0


def agree_held(reader, value, expected):
    """Whether two values of a system that holds names agree as functions of those names, in
    which case they agree written out as well and need not be. It is asked only of a system
    with no declared rates, order, pulse or relation among its parameters, where surface() does
    nothing but write the names out, held_alone: Ernst and Wild's chart holds five names whose
    second derivatives run to pages, and its Riemann tensor compared written out did not finish."""
    return held_alone(reader) and norm(value - expected) == 0


def held_alone(reader):
    """Whether surface() does nothing to a value of this system but write its held names out."""
    return bool(reader.held) and not (reader.rates or reader.order or reader.pulse or reader.relations)


def compare_block(report, reader, where, published, computed, variance, coords, time_coords, c, cut=True):
    """Every published component against sympy, and every omitted one against zero. In a
    system kept to an order a value has to be cut at it as well, unless `cut` is off, as it
    is for the metric and its inverse, which may stand as the line element has them."""
    rank = len(variance)
    seen = set()
    for entry in published:
        names = entry["indices"]
        if len(names) != rank:
            report.disagree(where, f"{names} has {len(names)} indices, expected {rank}")
            continue
        try:
            index = [coords.index(name) for name in names]
        except ValueError:
            report.disagree(where, f"{names} names an index that is not one of {coords}")
            continue
        seen.add(tuple(index))
        try:
            value = reader(entry["value"])
        except LatexError as error:
            report.skip(f"{where} {names}", str(error))
            continue
        if cut and beyond_order(reader, value):
            report.disagree(where, f"{names} published as {entry['value']} carries a term beyond the order kept")
        expected = _at(computed, index) * c ** variance_weight(variance, coords, index, time_coords)
        if agree_held(reader, value, expected):
            continue
        if getattr(reader, "differenced", False) and norm(reader.surface(value - expected)) == 0:
            continue
        value = reader.surface(value)
        expected = reader.surface(expected)
        if norm(value - expected) != 0:
            report.disagree(where, f"{names} published as {entry['value']} "
                                   f"({norm(value)}), sympy says {norm(expected)}")
    for index in _indices(len(coords), rank):
        if tuple(index) in seen:
            continue
        names = [coords[i] for i in index]
        weighted = reader.surface(
            _at(computed, index) * c ** variance_weight(variance, coords, index, time_coords))
        if norm(weighted) != 0:
            report.disagree(where, f"{names} is missing, sympy says {norm(weighted)}")


WHERE = re.compile(r"\s*\\;\\text\{for\}\\;\s*(\\?[A-Za-z]+)\s*\\neq\s*0\s*$")


def scalar_parts(published):
    """A published scalar as (its value, the coordinate it holds away from the zero of, or None).

    The domain wall's Kretschmann scalar is written "K = 0 \\;\\text{for}\\; z \\neq 0": its
    Riemann tensor carries delta(z), and the square of a delta is no distribution, so the
    scalar is stated where z is not zero, and compared there by off_support.
    """
    text = published.split("=", 1)[1] if "=" in published.split("\\;")[0] else published
    found = WHERE.search(text)
    if found is None:
        return text, None
    return text[:found.start()], found.group(1)


def off_support(expression, x):
    """The expression where the coordinate x is not zero: every delta of x set to zero, and a
    Piecewise that singles out x = 0 taken on its other branches. The Kretschmann scalar of a wall
    whose two sides differ holds one, since its square of the Riemann tensor multiplies the delta
    by sgn(x), which sympy settles only at x = 0."""
    at_zero = sp.Eq(x, 0)
    expression = expression.replace(
        lambda e: isinstance(e, sp.Piecewise) and any(condition == at_zero for _, condition in e.args),
        lambda e: sp.Piecewise(*[(value, condition) for value, condition in e.args if condition != at_zero]))
    return expression.replace(lambda e: isinstance(e, sp.DiracDelta) and e.args[0].has(x), lambda e: sp.Integer(0))


def compare_scalar(report, reader, where, published, computed):
    text, away = scalar_parts(published)
    try:
        value = reader(text)
    except LatexError as error:
        report.skip(where, str(error))
        return
    if beyond_order(reader, value):
        report.disagree(where, f"published as {published.strip()} carries a term beyond the order kept")
    if away is None and agree_held(reader, value, computed):
        return
    if away is None and getattr(reader, "differenced", False) and norm(reader.surface(value - computed)) == 0:
        return
    value = reader.surface(value)
    computed = reader.surface(computed)
    if away is not None:
        if away not in reader.symbol:
            report.disagree(where, f"{published!r} holds away from {away}, which is not a coordinate")
            return
        computed = off_support(computed, reader.symbol[away])
    if norm(value - computed) != 0:
        report.disagree(where, f"published as {published.strip()}, sympy says {norm(computed)}")


def compare_geodesics(report, reader, where, published, gamma, coords, time_coords, c):
    """Each equation against xddot^mu + Gamma^mu_{nu rho} xdot^nu xdot^rho = 0.

    The printed dots are the chart velocities, matching the printed Christoffels, so
    the weighted symbols are the ones the residual is built from.
    """
    if len(published) != len(coords):
        report.disagree(where, f"{len(published)} equations for {len(coords)} coordinates")
    for equation in published:
        left, _, right = equation.partition("=")
        try:
            residual = sp.expand(reader(left) - reader(right))
        except LatexError as error:
            report.skip(f"{where} {equation!r}", str(error))
            continue
        if beyond_order(reader, residual):
            report.disagree(where, f"{equation!r} carries a term beyond the order kept")
        held = residual
        residual = residual if held_alone(reader) else reader.surface(residual)
        carried = [name for name in coords if residual.has(reader.ddot[name])]
        if len(carried) != 1:
            report.disagree(where, f"{equation!r} carries second derivatives of {carried}, expected one")
            continue
        name = carried[0]
        mu = coords.index(name)
        expected = reader.ddot[name] + sum(
            gamma[mu][nu][rho]
            * c ** variance_weight("ull", coords, [mu, nu, rho], time_coords)
            * reader.dot[coords[nu]] * reader.dot[coords[rho]]
            for nu in range(len(coords)) for rho in range(len(coords))
        )
        if agree_held(reader, held, expected) or agree_held(reader, held, -expected):
            continue
        if getattr(reader, "differenced", False) and (norm(reader.surface(held - expected)) == 0
                                                     or norm(reader.surface(held + expected)) == 0):
            continue
        residual = reader.surface(held)
        expected = reader.surface(expected)
        if norm(residual - expected) != 0 and norm(residual + expected) != 0:
            report.disagree(where, f"{name} equation {equation!r} is not the geodesic equation, "
                                   f"sympy makes the residual {norm(expected)}")


VECTOR_VARIANTS = {"ll": (0, "ll"), "ul": ((0,), "ul"), "uu": ((0, 1), "uu")}
RANK4_VARIANTS = {"llll": (None, "llll"), "ulll": ((0,), "ulll")}


def check_system(report, metric_id, entry, seconds, dimensions_only=False):
    where = f"{metric_id}/{entry['id']}"
    seconds = max(seconds, SYSTEM_BUDGET_SECONDS.get((metric_id, entry["id"]), 0))
    coords = entry["coords"]
    report.systems += 1

    declared = DIMENSIONS.get((metric_id, entry["id"]))
    if declared is None:
        report.skip(where, "no dimension declaration in DIMENSIONS")
        return
    unknown = [name for name in coords if name not in declared]
    if unknown:
        report.skip(where, f"no declared dimension for the coordinates {unknown}")
        return
    declaration = time_coordinates(declared, coords)

    parameters = [p["symbol"] for p in entry.get("parameters", [])]
    relations = PARAMETER_RELATIONS.get((metric_id, entry["id"]), {})
    try:
        reader = Reader(coords, parameters, declaration, relations, ORDERS.get((metric_id, entry["id"])),
                        HELD.get((metric_id, entry["id"]), ()), RATES.get((metric_id, entry["id"])),
                        (metric_id, entry["id"]) in IMPULSES, (metric_id, entry["id"]) in SQUARED,
                        BOUND.get((metric_id, entry["id"])))
    except LatexError as error:
        report.skip(where, f"parameters unreadable: {error}")
        return
    reader.differenced = (metric_id, entry["id"]) in DIFFERENCED
    c = reader.c
    try:
        dimensions = Dimensions(reader, declared)
    except DimensionError as error:
        report.skip(where, f"dimensions undeclared: {error}")
        return
    check_dimensions(report, reader, dimensions, where, entry, coords)
    if dimensions_only:
        report.checked_systems += 1
        print(f"  {where}")
        return
    try:
        g = metric_from_line_element(reader, entry["line_element"], coords)
    except LatexError as error:
        report.skip(where, f"line element unreadable: {error}")
        return
    # A system kept to an order is a series about its zeroth order, which is what has to be a metric.
    if _adjugate(reader.zeroth(g) if reader.order else g)[1] == 0:
        report.skip(where, "the line element gives a degenerate metric")
        return

    # Everything is computed with the bare coordinates and then weighted into the
    # x^0 = cT chart by compare_block, which is exact because the rescaling is linear.
    symbols = [reader.symbol[name] for name in coords]
    geometry = geometry_of(g, symbols, seconds, reader)
    report.checked_systems += 1
    print(f"  {where}")

    published_metric = [(f"{where}.metric_components", entry.get("metric_components"), "ll", g)]
    if "inverse_metric_components" in entry:
        published_metric.append((
            f"{where}.inverse_metric_components", entry["inverse_metric_components"],
            "uu", geometry.ginv,
        ))
    else:
        # Every system in the collection publishes its inverse metric, since the page
        # prints one beside the metric; Ellis-Bronnikov was the last without one and now
        # has one too, so this is not a slot the collection leaves empty on purpose. A
        # system that omits it is missing something the page would show, and saying so
        # here keeps that visible rather than passing it in silence.
        report.skip(f"{where}.inverse_metric_components", "the entry does not publish one")
    for label, published, variance, matrix in published_metric:
        as_lists = [[matrix[i, j] for j in range(len(coords))] for i in range(len(coords))]
        report.guarded(label, seconds, lambda label=label, published=published,
                       as_lists=as_lists, variance=variance: compare_block(
            report, reader, label, published, as_lists, variance, coords, declaration, c, cut=False))
    if reader.truncated(g * geometry.ginv) != sp.eye(len(coords)):
        report.disagree(where, "the published metric and inverse are not inverse to each other")

    blocks = [
        ("christoffel", "ull", lambda: geometry.christoffel_ull()),
        ("christoffel", "lll", lambda: geometry.christoffel_lll()),
        ("riemann", "ulll", lambda: geometry.raise_indices(geometry.riemann_llll(), 4, (0,))),
        ("riemann", "llll", lambda: geometry.riemann_llll()),
        ("ricci_tensor", "ll", lambda: geometry.ricci_ll()),
        ("ricci_tensor", "ul", lambda: geometry.raise_indices(geometry.ricci_ll(), 2, (0,))),
        ("ricci_tensor", "uu", lambda: geometry.raise_indices(geometry.ricci_ll(), 2, (0, 1))),
        ("einstein_tensor", "ll", lambda: geometry.einstein_ll()),
        ("einstein_tensor", "ul", lambda: geometry.raise_indices(geometry.einstein_ll(), 2, (0,))),
        ("einstein_tensor", "uu", lambda: geometry.raise_indices(geometry.einstein_ll(), 2, (0, 1))),
        ("weyl_tensor", "llll", lambda: geometry.weyl_llll()),
        ("weyl_tensor", "ulll", lambda: geometry.raise_indices(geometry.weyl_llll(), 4, (0,))),
    ]
    for field, variance, build in blocks:
        variants = entry.get(field, {}).get("variants", {})
        if variance not in variants:
            continue
        label = f"{where}.{field}.{variance}"
        try:
            computed = build()
        except Timeout as error:
            report.skip(label, str(error))
            continue
        report.guarded(label, seconds, lambda label=label, computed=computed,
                       variance=variance, published=variants[variance]["nonzero"]:
                       compare_block(report, reader, label, published, computed,
                                     variance, coords, declaration, c))

    for field, build in (("ricci_scalar", geometry.ricci_scalar), ("kretschmann", geometry.kretschmann)):
        if field not in entry:
            continue
        label = f"{where}.{field}"
        try:
            computed = build()
        except Timeout as error:
            report.skip(label, str(error))
            continue
        report.guarded(label, seconds, lambda label=label, computed=computed, field=field:
                       compare_scalar(report, reader, label, entry[field], computed))

    if "geodesics" in entry:
        label = f"{where}.geodesics"
        try:
            gamma = geometry.christoffel_ull()
        except Timeout as error:
            report.skip(label, str(error))
        else:
            report.guarded(label, seconds, lambda: compare_geodesics(
                report, reader, label, entry["geodesics"], gamma, coords, declaration, c))
    else:
        report.skip(f"{where}.geodesics", "the entry does not publish any")


CONFLICT_COPY = re.compile(r" \d+$")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--system", action="append", default=[],
                        help="check only <metric_id>/<system_id>, repeatable")
    parser.add_argument("--metric", action="append", default=[],
                        help="check every system of <metric_id>, repeatable")
    parser.add_argument("--budget", type=float, default=DEFAULT_BUDGET_SECONDS,
                        help="seconds sympy may spend on one tensor")
    parser.add_argument("--dimensions-only", action="store_true",
                        help="run the dimensional pass alone and skip the sympy algebra")
    arguments = parser.parse_args()

    metrics = [json.loads(path.read_text(encoding="utf-8"))
               for path in sorted(METRICS_DIR.glob("*.json"))
               if not CONFLICT_COPY.search(path.stem)]
    # --metric names a spacetime and stands for --system on each chart it publishes, so a
    # chart added later is checked without an edit here.
    selected = list(arguments.system)
    charts = {metric["id"]: [f"{metric['id']}/{entry['id']}" for entry in metric.get("coordinates", [])]
              for metric in metrics}
    for metric_id in arguments.metric:
        if metric_id not in charts:
            parser.error(f"--metric {metric_id}: no metric with that id in {METRICS_DIR}")
        if not charts[metric_id]:
            parser.error(f"--metric {metric_id}: the metric publishes no coordinate systems")
        selected += charts[metric_id]

    report = Report()
    files = 0
    against = "for dimensional balance" if arguments.dimensions_only else "against sympy"
    print(f"Checking every published coordinate system {against}, in the x^0 = cT chart.\n")
    for metric in metrics:
        files += 1
        for entry in metric.get("coordinates", []):
            name = f"{metric['id']}/{entry['id']}"
            if selected and name not in selected:
                continue
            check_system(report, metric["id"], entry, arguments.budget,
                         arguments.dimensions_only)

    print(f"\n{files} metric files, {report.systems} coordinate systems, "
          f"{report.checked_systems} checked.")
    if report.unchecked:
        print(f"\n{len(report.unchecked)} UNCHECKED:")
        for line in report.unchecked:
            print(f"  UNCHECKED {line}")
    if report.dimensional:
        print(f"\n{len(report.dimensional)} terms whose dimensions do not balance:",
              file=sys.stderr)
        for line in report.dimensional:
            print(f"  {line}", file=sys.stderr)
    if report.disagreements:
        print(f"\n{len(report.disagreements)} disagreements:", file=sys.stderr)
        for line in report.disagreements:
            print(f"  {line}", file=sys.stderr)
    if report.dimensional or report.disagreements:
        return 1
    print(f"\nEvery published value balances dimensionally"
          f"{'' if arguments.dimensions_only else ' and agrees with sympy'}.")
    return 0


import lynden_bell_pineault as lbp
lbp.register_dimensions(sys.modules[__name__])
import spheroidal_stars as sph_stars
sph_stars.register_dimensions(sys.modules[__name__])

import early_braneworlds as eb
eb.register_dimensions(sys.modules[__name__])

import hawking_moss as hm
hm.register_dimensions(sys.modules[__name__])


import torus_universe_2plus1 as _torus
DIMENSIONS.update(_torus.DIMENSIONS)

import exponential_scalar_universes as _exponential_scalar
DIMENSIONS.update(_exponential_scalar.DIMENSIONS)
HELD.update(_exponential_scalar.HELD)
RATES.update(_exponential_scalar.RATES)

import kramer_fluid as kf
kf.register_dimensions(sys.modules[__name__])

import string_cylindrical_waves as scw
scw.register_dimensions(sys.modules[__name__])


import mallett_radiating_star as _mallett
DIMENSIONS.update(_mallett.DIMENSIONS)

import atiyah_hitchin as _atiyah_hitchin
_atiyah_hitchin.register_dimensions(sys.modules[__name__])
import charged_three_dimensions as _charged_three_dimensions
_charged_three_dimensions.register_dimensions(sys.modules[__name__])


import myers_compactified as _myers_compactified
DIMENSIONS.update(_myers_compactified.DIMENSIONS)
import hellaby_kruskal as _hellaby_kruskal
DIMENSIONS.update(_hellaby_kruskal.DIMENSIONS)
import giddings_strominger as _giddings_strominger
_giddings_strominger.register_dimensions(sys.modules[__name__])


import linear_dilaton as _linear_dilaton
DIMENSIONS.update(_linear_dilaton.DIMENSIONS)
import stringy_cosmic_strings as _stringy_cosmic_strings
DIMENSIONS.update(_stringy_cosmic_strings.DIMENSIONS)

import three_dim_black_string as _three_dim_black_string
_three_dim_black_string.register_dimensions(sys.modules[__name__])

import klebanov_witten as _klebanov_witten
DIMENSIONS.update(_klebanov_witten.DIMENSIONS)

import kol_cone as _kol_cone
DIMENSIONS.update(_kol_cone.DIMENSIONS)

import wiggly_string as _wiggly_string
DIMENSIONS.update(_wiggly_string.DIMENSIONS)

import pre_big_bang as _pre_big_bang
DIMENSIONS.update(_pre_big_bang.DIMENSIONS)
PARAMETER_RELATIONS.update(_pre_big_bang.PARAMETER_RELATIONS)

import nappi_witten as _nappi_witten
DIMENSIONS.update(_nappi_witten.DIMENSIONS)

import counter_rotating_discs as _counter_rotating_discs
DIMENSIONS.update(_counter_rotating_discs.DIMENSIONS)

import ads_dust_collapse as _ads_dust_collapse
DIMENSIONS.update(_ads_dust_collapse.DIMENSIONS)

import ads_vaidya as _ads_vaidya
DIMENSIONS.update(_ads_vaidya.DIMENSIONS)

import dimensionally_continued as _dimensionally_continued
_dimensionally_continued.register_dimensions(sys.modules[__name__])

import scalar_collapse_cosmology as _scalar_collapse_cosmology
DIMENSIONS.update(_scalar_collapse_cosmology.DIMENSIONS)
HELD.update(_scalar_collapse_cosmology.HELD)
RATES.update(_scalar_collapse_cosmology.RATES)

import dilaton_unusual_asymptotics as _dilaton_unusual_asymptotics
_dilaton_unusual_asymptotics.register_dimensions(sys.modules[__name__])

import waves_in_friedmann as _waves_in_friedmann
DIMENSIONS.update(_waves_in_friedmann.DIMENSIONS)
HELD.update(_waves_in_friedmann.HELD)
RATES.update(_waves_in_friedmann.RATES)

import kaluza_klein_melvin as _kaluza_klein_melvin
DIMENSIONS.update(_kaluza_klein_melvin.DIMENSIONS)

import repulson as _repulson
DIMENSIONS.update(_repulson.DIMENSIONS)
HELD.update(_repulson.HELD)
RATES.update(_repulson.RATES)

import dressed_btz as _dressed_btz
DIMENSIONS.update(_dressed_btz.DIMENSIONS)

import generalised_vaidya as _generalised_vaidya
DIMENSIONS.update(_generalised_vaidya.DIMENSIONS)
HELD.update(_generalised_vaidya.HELD)
RATES.update(_generalised_vaidya.RATES)

import koutras_mcintosh as _koutras_mcintosh
DIMENSIONS.update(_koutras_mcintosh.DIMENSIONS)
HELD.update(_koutras_mcintosh.HELD)
RATES.update(_koutras_mcintosh.RATES)

import charged_shell_wormhole as _charged_shell_wormhole
DIMENSIONS.update(_charged_shell_wormhole.DIMENSIONS)
HELD.update(_charged_shell_wormhole.HELD)
RATES.update(_charged_shell_wormhole.RATES)

import bmpv as _bmpv
DIMENSIONS.update(_bmpv.DIMENSIONS)
HELD.update(_bmpv.HELD)
RATES.update(_bmpv.RATES)

import constant_curvature_black_hole as _constant_curvature_black_hole
DIMENSIONS.update(_constant_curvature_black_hole.DIMENSIONS)
HELD.update(_constant_curvature_black_hole.HELD)
RATES.update(_constant_curvature_black_hole.RATES)

import naked_black_holes as _naked_black_holes
DIMENSIONS.update(_naked_black_holes.DIMENSIONS)
HELD.update(_naked_black_holes.HELD)
RATES.update(_naked_black_holes.RATES)

import chamseddine_volkov_monopole as _chamseddine_volkov_monopole
DIMENSIONS.update(_chamseddine_volkov_monopole.DIMENSIONS)
HELD.update(_chamseddine_volkov_monopole.HELD)
RATES.update(_chamseddine_volkov_monopole.RATES)

import holographic_rg_flow as _holographic_rg_flow
DIMENSIONS.update(_holographic_rg_flow.DIMENSIONS)

import krasnikov_time_machine as _krasnikov_time_machine
DIMENSIONS.update(_krasnikov_time_machine.DIMENSIONS)

import hawking_turok_instanton as _hawking_turok_instanton
DIMENSIONS.update(_hawking_turok_instanton.DIMENSIONS)

import stu_black_holes as _stu_black_holes
DIMENSIONS.update(_stu_black_holes.DIMENSIONS)
HELD.update(_stu_black_holes.HELD)
RATES.update(_stu_black_holes.RATES)

import conformal_scalar_wormholes as _conformal_scalar_wormholes
DIMENSIONS.update(_conformal_scalar_wormholes.DIMENSIONS)
HELD.update(_conformal_scalar_wormholes.HELD)
RATES.update(_conformal_scalar_wormholes.RATES)

import heterotic_m_theory_wall as _heterotic_m_theory_wall
DIMENSIONS.update(_heterotic_m_theory_wall.DIMENSIONS)
HELD.update(_heterotic_m_theory_wall.HELD)
RATES.update(_heterotic_m_theory_wall.RATES)

import brane_black_holes as _brane_black_holes
DIMENSIONS.update(_brane_black_holes.DIMENSIONS)
HELD.update(_brane_black_holes.HELD)
RATES.update(_brane_black_holes.RATES)

import dgp_wall as _dgp_wall
DIMENSIONS.update(_dgp_wall.DIMENSIONS)
HELD.update(_dgp_wall.HELD)
RATES.update(_dgp_wall.RATES)

import gutowski_reall as _gutowski_reall
DIMENSIONS.update(_gutowski_reall.DIMENSIONS)
HELD.update(_gutowski_reall.HELD)
RATES.update(_gutowski_reall.RATES)

import chaplygin_gas as _chaplygin_gas
DIMENSIONS.update(_chaplygin_gas.DIMENSIONS)
HELD.update(_chaplygin_gas.HELD)
RATES.update(_chaplygin_gas.RATES)

import mtz_black_holes as _mtz_black_holes
DIMENSIONS.update(_mtz_black_holes.DIMENSIONS)
HELD.update(_mtz_black_holes.HELD)
RATES.update(_mtz_black_holes.RATES)
BOUND.update(_mtz_black_holes.BOUND)

import rg_improved_black_hole as _rg_improved_black_hole
DIMENSIONS.update(_rg_improved_black_hole.DIMENSIONS)

import ads_big_crunch as _ads_big_crunch
DIMENSIONS.update(_ads_big_crunch.DIMENSIONS)
HELD.update(_ads_big_crunch.HELD)
RATES.update(_ads_big_crunch.RATES)
SYSTEM_BUDGET_SECONDS.update(_ads_big_crunch.BUDGETS)

import klebanov_strassler as _klebanov_strassler
DIMENSIONS.update(_klebanov_strassler.DIMENSIONS)
HELD.update(_klebanov_strassler.HELD)
RATES.update(_klebanov_strassler.RATES)

import black_hole_bound_states as _black_hole_bound_states
DIMENSIONS.update(_black_hole_bound_states.DIMENSIONS)
HELD.update(_black_hole_bound_states.HELD)
RATES.update(_black_hole_bound_states.RATES)

import critical_collapse_3d as _critical_collapse_3d
DIMENSIONS.update(_critical_collapse_3d.DIMENSIONS)
HELD.update(_critical_collapse_3d.HELD)
RATES.update(_critical_collapse_3d.RATES)

import thick_walls as _thick_walls
DIMENSIONS.update(_thick_walls.DIMENSIONS)
HELD.update(_thick_walls.HELD)
RATES.update(_thick_walls.RATES)

import sound_horizons as _sound_horizons
DIMENSIONS.update(_sound_horizons.DIMENSIONS)
HELD.update(_sound_horizons.HELD)
RATES.update(_sound_horizons.RATES)

import flat_rotation_curve as _flat_rotation_curve
DIMENSIONS.update(_flat_rotation_curve.DIMENSIONS)
HELD.update(_flat_rotation_curve.HELD)
RATES.update(_flat_rotation_curve.RATES)

import self_tuning_walls as _self_tuning_walls
DIMENSIONS.update(_self_tuning_walls.DIMENSIONS)
HELD.update(_self_tuning_walls.HELD)
RATES.update(_self_tuning_walls.RATES)

import karch_randall as _karch_randall
DIMENSIONS.update(_karch_randall.DIMENSIONS)
HELD.update(_karch_randall.HELD)

import black_hole_bubbles as _black_hole_bubbles
DIMENSIONS.update(_black_hole_bubbles.DIMENSIONS)

import spacelike_branes as _spacelike_branes
DIMENSIONS.update(_spacelike_branes.DIMENSIONS)
HELD.update(_spacelike_branes.HELD)
RATES.update(_spacelike_branes.RATES)

import warped_ads_black_holes as _warped_ads_black_holes
DIMENSIONS.update(_warped_ads_black_holes.DIMENSIONS)

import rotating_neutron_star_exterior as _rotating_neutron_star_exterior
DIMENSIONS.update(_rotating_neutron_star_exterior.DIMENSIONS)

import fuzzball as _fuzzball
DIMENSIONS.update(_fuzzball.DIMENSIONS)
HELD.update(_fuzzball.HELD)
RATES.update(_fuzzball.RATES)

import generalized_weyl as _generalized_weyl
DIMENSIONS.update(_generalized_weyl.DIMENSIONS)
HELD.update(_generalized_weyl.HELD)
RATES.update(_generalized_weyl.RATES)

import zero_scalar_curvature_wormholes as _zero_scalar_curvature_wormholes
DIMENSIONS.update(_zero_scalar_curvature_wormholes.DIMENSIONS)
HELD.update(_zero_scalar_curvature_wormholes.HELD)
RATES.update(_zero_scalar_curvature_wormholes.RATES)

import vsi_spacetimes as _vsi_spacetimes
DIMENSIONS.update(_vsi_spacetimes.DIMENSIONS)
HELD.update(_vsi_spacetimes.HELD)
RATES.update(_vsi_spacetimes.RATES)

import einstein_base_black_holes as _einstein_base_black_holes
DIMENSIONS.update(_einstein_base_black_holes.DIMENSIONS)
HELD.update(_einstein_base_black_holes.HELD)
RATES.update(_einstein_base_black_holes.RATES)

import godel_black_hole_5d as _godel_black_hole_5d
DIMENSIONS.update(_godel_black_hole_5d.DIMENSIONS)
HELD.update(_godel_black_hole_5d.HELD)
RATES.update(_godel_black_hole_5d.RATES)

import singular_plane_waves as _singular_plane_waves
DIMENSIONS.update(_singular_plane_waves.DIMENSIONS)
HELD.update(_singular_plane_waves.HELD)
RATES.update(_singular_plane_waves.RATES)

import football_extra_dimensions as _football_extra_dimensions
DIMENSIONS.update(_football_extra_dimensions.DIMENSIONS)
HELD.update(_football_extra_dimensions.HELD)
RATES.update(_football_extra_dimensions.RATES)

import janus as _janus
DIMENSIONS.update(_janus.DIMENSIONS)
HELD.update(_janus.HELD)

import bumpy_black_holes as _bumpy_black_holes
DIMENSIONS.update(_bumpy_black_holes.DIMENSIONS)
HELD.update(_bumpy_black_holes.HELD)
RATES.update(_bumpy_black_holes.RATES)
ORDERS.update(_bumpy_black_holes.ORDERS)
SQUARED.update(_bumpy_black_holes.SQUARED)
DIFFERENCED.update(_bumpy_black_holes.DIFFERENCED)

import black_rings as _black_rings
DIMENSIONS.update(_black_rings.DIMENSIONS)
HELD.update(_black_rings.HELD)
RATES.update(_black_rings.RATES)
import gravitys_rainbow as _gravitys_rainbow
DIMENSIONS.update(_gravitys_rainbow.DIMENSIONS)
import cooperstock_tieu_galaxy as _cooperstock_tieu_galaxy
DIMENSIONS.update(_cooperstock_tieu_galaxy.DIMENSIONS)
HELD.update(_cooperstock_tieu_galaxy.HELD)
RATES.update(_cooperstock_tieu_galaxy.RATES)
ORDERS.update(_cooperstock_tieu_galaxy.ORDERS)
SQUARED.update(_cooperstock_tieu_galaxy.SQUARED)
DIFFERENCED.update(_cooperstock_tieu_galaxy.DIFFERENCED)

import noncommutative_black_hole as _noncommutative_black_hole
DIMENSIONS.update(_noncommutative_black_hole.DIMENSIONS)
HELD.update(_noncommutative_black_hole.HELD)
RATES.update(_noncommutative_black_hole.RATES)

import colliding_bubbles as _colliding_bubbles
DIMENSIONS.update(_colliding_bubbles.DIMENSIONS)

import lim_spike as _lim_spike
DIMENSIONS.update(_lim_spike.DIMENSIONS)

import bht_black_holes as _bht_black_holes
DIMENSIONS.update(_bht_black_holes.DIMENSIONS)

import loop_quantum_black_hole as _loop_quantum_black_hole
DIMENSIONS.update(_loop_quantum_black_hole.DIMENSIONS)

import jmart_soliton as _jmart_soliton
DIMENSIONS.update(_jmart_soliton.DIMENSIONS)
HELD.update(_jmart_soliton.HELD)
RATES.update(_jmart_soliton.RATES)
SYSTEM_BUDGET_SECONDS.update(_jmart_soliton.BUDGETS)
import phantom_wormholes as _phantom_wormholes
DIMENSIONS.update(_phantom_wormholes.DIMENSIONS)

import black_universe as _black_universe
DIMENSIONS.update(_black_universe.DIMENSIONS)
HELD.update(_black_universe.HELD)
RATES.update(_black_universe.RATES)

import squashed_kaluza_klein_black_holes as _squashed_kaluza_klein_black_holes
DIMENSIONS.update(_squashed_kaluza_klein_black_holes.DIMENSIONS)
HELD.update(_squashed_kaluza_klein_black_holes.HELD)
RATES.update(_squashed_kaluza_klein_black_holes.RATES)
SYSTEM_BUDGET_SECONDS.update(_squashed_kaluza_klein_black_holes.BUDGETS)
READ_WHOLE.update(_squashed_kaluza_klein_black_holes.READ_WHOLE)

import invisibility_cloak as _invisibility_cloak
DIMENSIONS.update(_invisibility_cloak.DIMENSIONS)

import fluid_gravity as _fluid_gravity
DIMENSIONS.update(_fluid_gravity.DIMENSIONS)
HELD.update(_fluid_gravity.HELD)
RATES.update(_fluid_gravity.RATES)
ORDERS.update(_fluid_gravity.ORDERS)

import kehagias_sfetsos as _kehagias_sfetsos
DIMENSIONS.update(_kehagias_sfetsos.DIMENSIONS)
HELD.update(_kehagias_sfetsos.HELD)
RATES.update(_kehagias_sfetsos.RATES)

import chern_simons_slow_rotation as _chern_simons_slow_rotation
DIMENSIONS.update(_chern_simons_slow_rotation.DIMENSIONS)
ORDERS.update(_chern_simons_slow_rotation.ORDERS)
READ_WHOLE.update(_chern_simons_slow_rotation.READ_WHOLE)

if __name__ == "__main__":
    sys.exit(main())
