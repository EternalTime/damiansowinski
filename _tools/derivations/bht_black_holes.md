# The Black Holes of BHT Massive Gravity: derivation notes

## What the page prints

Julio Oliva, David Tempo, and Ricardo Troncoso, JHEP 2009(07) 011, arXiv:0905.1545 (OTT below), solved the field equations of Bergshoeff, Hohm, and Townsend's massive gravity, Phys. Rev. Lett. 102 (2009) 201301, arXiv:0901.1766, as OTT print them in their (7)-(10):
$I = \frac{1}{16\pi G}\int d^3x\sqrt{-g}\left(R - 2\lambda - K/m^2\right)$, $K = R_{\mu\nu}R^{\mu\nu} - \tfrac38R^2$, and $G_{\mu\nu} + \lambda g_{\mu\nu} - K_{\mu\nu}/(2m^2) = 0$ with
$K_{\mu\nu} = 2\nabla^2R_{\mu\nu} - \tfrac12(\nabla_\mu\nabla_\nu R + g_{\mu\nu}\nabla^2R) - 8R_{\mu\rho}R^\rho{}_\nu + \tfrac92RR_{\mu\nu} + g_{\mu\nu}(3R_{\alpha\beta}R^{\alpha\beta} - \tfrac{13}{8}R^2)$, in the signature $(-,+,+)$ (their footnote 3).
Every solution is at the special point $m^2 = \lambda$ (their (12)), where the theory has one vacuum, of curvature $\Lambda = 2\lambda$ (their (13)).
The page writes the action without naming its quadratic term, since $K$ alone is the Kretschmann scalar on every page; $K_{\mu\nu}$ keeps OTT's letter, with its indices.

The page prints six charts, every one in the chart $x^0 = ct$ with $t$ a time, as the collection keeps factors of $c$:

- `static`, OTT (24), $f = r^2/l^2 + br - \mu$ at $m^2 = \lambda = -1/(2l^2)$; the horizons $r_\pm$ are OTT's (25)-(27).
- `soliton`, OTT (50), with their $a$ written $\alpha$ (the page keeps $a$ for the rotation) and their dimensionless time written $ct/l$, which is their (52) $t \to lt$.
- `kink`, OTT (56), written with $l^2$ outside the bracket of $dz^2 + e^{2z}d\phi^2$: their (55) gives it, $r - r_+ = le^z$ in the extremal hole, and so does their statement that $a = 0$ is the massless BTZ hole, $-e^{2z}c^2dt^2 + l^2dz^2 + l^2e^{2z}d\phi^2$ with $r = le^z$. Their constant $a = r_+/l$ is the extremal horizon over $l$, and the extremal horizon is $r_+ = -bl^2/2$, so the page writes $a = -bl/2$ and keeps $b$ for the hair; $\phi$ runs over the whole line, since the kink is the extremal hole with its time and angle exchanged and the extremal Euclidean time has no period.
- `wormhole`, OTT (49), with $l^2$ outside the bracket of $dz^2 + \rho_0^2\cosh^2z\,d\phi^2$, as their neck "of radius $\rho_0 l$" requires.
- `de_sitter`, OTT (57), $f = -r^2/l^2 + br - \mu$ at $m^2 = \lambda = 1/(2l^2)$, with OTT's event horizon $r_+$ and cosmological horizon $r_{++}$ of their (58)-(61).
- `flat`, OTT (70), $f = br - \mu$, at $\lambda = m^2 = 0$, where the field equations multiplied by $m^2$ are $K_{\mu\nu} = 0$ (OTT (69): the action at $\lambda = m^2$ reduces to $\int\sqrt{-g}K$).

OTT's gravitational solitons of positive and vanishing cosmological constant, their (66) and (71), are not printed.

The rotating hole, Giribet, Oliva, Tempo, and Troncoso, Phys. Rev. D 80 (2009) 124046, arXiv:0909.2564, their (2)-(4), is described by the History and not printed as a chart.
With their $4GM$ written $\mu$ it solves the field equations to $10^{-59}$ at three points, with a vanishing Cotton tensor, and the controls ($\Xi$ for $\Xi^{1/2}$, the sign of $b$ in $N$ reversed, $m^2 = 1.1\lambda$) fail, which settles where each power $1/2$ stands; held in $r$, $H$, $N$, and $F$, its tensors were built in under 20 seconds, but the steps that check and write the printed values ran to the one-hour limit of processor time without writing, and no second form was tried.

## The checks

`bht_black_holes.py` holds each chart at rational points in forty digits, never symbolically, beside controls that have to fail:

- OTT's field equations (9)-(10) at the chart's couplings, every component (control: $m^2$ off the special point by a tenth; for the flat chart, the Einstein equations at $m^2 = 1$);
- a vanishing Cotton tensor $C_{\mu\nu} = g_{\mu\alpha}\epsilon^{\alpha\beta\gamma}\nabla_\beta(R_{\gamma\nu} - Rg_{\gamma\nu}/4)$, conformal flatness, which OTT cite from their conformal gravity article (arXiv:0905.1510);
- the metric function changed: $br^3$ in place of $br$ on the three charts in $r$, $\cosh2\rho$ in $g_{tt}$ on the soliton, $e^{2z}$ in $g_{tt}$ on the kink, and $\cosh z$ for $\cosh^2z$ on the wormhole, each of which misses the field equations;
- the Ricci scalar each convention prints, $-6/l^2 - 2b/r$ (OTT (23)), $6/l^2 - 2b/r$, $-2b/r$, OTT's (51) for the soliton, and $-2/l^2$ for the wormhole;
- on `static`, $f = (r - r_+)(r - r_-)/l^2$ with $b = -(r_+ + r_-)/l^2$ and $\mu = -r_+r_-/l^2$; on `de_sitter`, $f = -(r - r_+)(r - r_{++})/l^2$ and equal surface gravities at the two horizons, OTT (62).

`_tools/test_bht_black_holes.py` runs the checks again on the published charts and refuses the static hole with $2br$ in place of $br$.

`print_charts.py` prints the static, de Sitter, and flat charts in about 2 seconds each, the kink in 6, the wormhole in about 70, and the soliton in about 180, the soliton and the wormhole written back from exponentials in $\sinh$ and $\cosh$ by `chart_printer.hyperbolic`.

## The drawings

`bht_black_holes_drawings.py` registers itself at the end of `null_rays.py`, `slices.py`, `conformal.py`, `embedding.py`, and `curvature.py`.

- Spacetime diagrams: the plane of $t$ and the radial coordinate at $\phi = 0$ for every chart, each a totally geodesic plane, since nothing depends on $t$ or $\phi$ and no metric component joins them to the radial coordinate.
  The static hole is drawn at $l = 1$, $b = 1/l$, and $\mu = 2$, so $r_+ = l$ and $r_- = -2l$, one horizon about a spacelike singularity (OTT Sec. III A, $b > 0$, $\mu > 0$); the de Sitter hole at $b = 3/l$ and $\mu = 2$, so $r_+ = l$ and $r_{++} = 2l$; the flat hole at $\mu = 1$, in units of $r_+ = 1/b$; the soliton at $\alpha = 1/2$; the kink at $b = -1/l$, OTT's $a = 1/2$; the wormhole at $\rho_0 = 1$.
- Conformal diagram: the static hole on Kruskal's extension, $UV = (r_+ - r)/(r - r_-)$, analytic through the horizon, $-1$ on the conformal boundary and $r_+/|r_-| = 1/2$ on the singularity, which bows toward the centre and crosses the axis at $T = 2\arctan\sqrt{1/2}$.
  The conformal diagrams of the other charts are not drawn: OTT draw the causal structures of the soliton (that of anti-de Sitter space), the kink (their Fig. 4), the wormhole (that of two dimensional Minkowski space, their Fig. 3), and the holes of positive and vanishing cosmological constant (their Figs. 5 and 6), and each of those is a diagram of a spacetime other than the one embedded.
- Embedding diagram: the moment $t = 0$ of the static hole through both exteriors, as the BTZ hole's is drawn, in Euclidean space from the bifurcation circle $r_+ = l$ to the circle where $f = 1$, $r = (\sqrt{13} - 1)l/2 = 1.30\,l$, and in Minkowski space of three dimensions beyond it.
  The other charts draw other spacetimes than the static hole embedded, so `slices.py` hides the moment from their diagrams, and `exceptions/bht_black_holes.json` says so to the `Slices` tests.
- Curvature figure: the stored Kretschmann scalar of the static chart against $r$ from $l/4$ to $3l$, $(2b^2l^4 + 8bl^2r + 12r^2)/(l^4r^2)$, which does not depend on $\mu$, checked at three radii at two values of $\mu$, to fall outward, and to tend to $12/l^4$; the stored Ricci scalar is checked to be $-6/l^2 - 2b/r$.
