# The Chaplygin gas universe: derivation notes

The page holds four charts of a Friedmann universe filled with one fluid of pressure $p = -Ac^2/\rho^\alpha$, the Chaplygin gas at $\alpha = 1$, of Alexander Kamenshchik, Ugo Moschella, and Vincent Pasquier, "An alternative to quintessence", Phys. Lett. B 511, 265 (2001), gr-qc/0103004 (KMP), read from the arXiv TeX source, with the generalised gas of Maria da Conceição Bento, Orfeu Bertolami, and Anjan Ananda Sen, Phys. Rev. D 66, 043507 (2002), gr-qc/0202064.
Every chart is in the signature $(-,+,+,+)$, $\rho$ is the mass density, and $A > 0$.
`chaplygin_gas.py` beside this file holds the charts and their checks, and `chaplygin_gas_drawings.py` the drawings.

## The density

The conservation law $d(\rho a^3) = -(p/c^2)\,d(a^3)$, KMP's (Fried2), with $p = -Ac^2/\rho^\alpha$ gives $\frac{d}{d\ln a}\rho^{1+\alpha} = -3(1+\alpha)(\rho^{1+\alpha} - A)$, so

$$\rho^{1+\alpha} = A + \frac{B}{a^{3(1+\alpha)}},$$

KMP's (solution) at $\alpha = 1$ and Bento, Bertolami, and Sen's for the generalised gas.
With $n = 3(1 + \alpha)$ and $b = B/A$ the density is $\rho = A^{3/n}F$, $F = (1 + b/a^n)^{3/n}$, and the ratio of pressure to energy density is $w = p/(\rho c^2) = -A/\rho^{1+\alpha} = -a^n/(a^n + b)$.
The slopes are $a\,dF/da = -3(1 + w)F$, the conservation law again, and $a\,dw/da = nw(1 + w)$, and every curvature component is a rational function of $F$ and $w$, so the charts hold the two names with those slopes declared.
The exponent stands as $n$ since the checker's canonical form sorts the factors of a power by their exponents and cannot order $a^{3\alpha}$ and $a^3$, two factors of $a^{3(1+\alpha)}$; one power $a^n$ it can.
Friedmann's equation, KMP's (Fried1), is $H^2 = 8\pi G\rho/3 - kc^2/a^2 = c^2(F/\ell^2 - k/a^2)$, with $\ell^2 = 3c^2/(8\pi GA^{3/n})$ the square of the radius of the de Sitter space of density $A^{3/n}$.

## The charts and their sources

- `cosmic`, "Cosmic Time": the flat universe at $n = 6$ in the proper time of a comoving observer, with $a(t)$ a function. Its closed form is the inverse of KMP's (exact), $t = \frac{1}{6\sqrt[4]{A}}\left(\ln\frac{\sqrt[4]{A + B/a^6} + \sqrt[4]{A}}{\sqrt[4]{A + B/a^6} - \sqrt[4]{A}} - 2\arctan\sqrt[4]{1 + B/(Aa^6)}\right)$ in units with $8\pi G/3 = c = 1$, with the constant $\pi$ their review of 2004 with Gorini adds (gr-qc/0403062), which puts $t = 0$ at the big bang; with $q = (1 + b/a^6)^{1/4}$ it is $6ct/\ell = \ln\frac{q+1}{q-1} - 2\arctan q + \pi$.
- `scale_factor`, "Scale Factor Time": the flat universe for any $n \ne 0$ with $a$ as the time, $c\,dt = \ell\,da/(a\sqrt{F})$.
  The scale factor is explicit in it, as it is in no closed form of $t$.
- `curved_scale_factor`, "Scale Factor Time, Curved": the same with space of curvature $k$ at $a = 1$, so that $a$ is a pure number and $r$ a length, as on Friedmann's page; $\ell^2da^2/(a^2F - k\ell^2)$ is $c^2dt^2$.
  KMP's closed universe takes $a$ itself as the radius, which is $a/\sqrt{k}$ here.
- `scalar_field`, "Scalar Field Time": the flat universe at $n = 6$ and $b > 0$ with KMP's scalar field as the time, from their (scalar6), $a^6 = 4Be^{6\phi}/(A(1 - e^{6\phi})^2) = b/\sinh^2 3\phi$, on the branch $\phi < 0$ they take, where $a$ grows with $\phi$; the coordinate is written $\psi$ since the curved chart's azimuth is $\phi$.
  There $F = \cosh 3\psi$ and $c\,dt = \ell\sqrt{\cosh 3\psi}\,d\psi/|\sinh 3\psi|$, and the potential is KMP's (potential), $V = \frac{1}{2}\sqrt{A}(\cosh 3\psi + 1/\cosh 3\psi)$.
  The scale factor is written $(\sqrt{b}/\sinh(-3\psi))^{1/3}$, whose base is positive on the chart, so that its root is real in every program that reads it.

The chart in conformal time, and a chart of the closed universe in cosmic time, would hold their scale factor only as the inverse of a hypergeometric function or of a hyperelliptic integral, so neither is given.

## Two misprints of the founding article

Both stand in KMP and in their review of 2004, and the page repeats neither.

1. Late in the flat universe the gas is a cosmological constant $\sqrt{A}$ and a stiff fluid whose coefficient is printed $\sqrt{B/4A}$ in their (stiff) and (stiffpr); expanding $\rho = \sqrt{A + B/a^6}$ gives $B/(2\sqrt{A})$.
2. The greatest and the least radius of the closed universe are printed as $a_1$ and $a_2$ in their (amax) and (amin); the roots of $Ax^3 - x + B$ in $x = a^2$ are $a_1^2$ and $a_2^2$.

## The checks

Each chart is checked apart from its printed tensors, in `chaplygin_gas.chart_check`, at points in thirty digits and with no symbolic determinant.

- All four: the mixed Einstein tensor is diagonal with $G^0{}_0 = -3F/\ell^2$, Friedmann's equation with the density of the conservation law, and $G^i{}_i = -3F^{-\alpha}/\ell^2$, which is $8\pi Gp/c^4$ of the equation of state, $\alpha = n/3 - 1$; the two charts in the scale factor at five members, among them a phantom gas, $b < 0$, and one with $n < 0$, which is $\alpha < -1$, and the curved one at $k$ of both signs and at $k = 0$.
- `cosmic`: the closed form of $t$ has the slope $\ell/(a\sqrt{F})$ and is zero at the big bang, where it is dust's $\frac{2}{3}\ell a^{3/2}/b^{1/4}$.
- `scalar_field`: the chart is the scale factor chart at $n = 6$ pulled back along $a(\psi)$, and $\psi$ solves Einstein's equations of a minimally coupled field, $G_{\mu\nu} = 3\partial_\mu\psi\partial_\nu\psi - \frac{3}{2}g_{\mu\nu}((\partial\psi)^2 + 2V/\ell^2)$, and its wave equation, $\Box\psi = V'/\ell^2$, with $V = \frac{1}{2}(\cosh 3\psi + 1/\cosh 3\psi)$.

`verify_metrics.py --metric chaplygin_gas` checks every printed value of the four charts against sympy and the dimensions of every term; it took 2 seconds on 28 November 2026, and the four charts printed in under ten.
`_tools/test_chaplygin_gas.py` holds each line element to the gas's equations at points, the History's and the Related entries' formulas to the same, and the drawings to the members they draw.

## The drawings

Every drawing is of the Chaplygin gas, $n = 6$, in units of $\ell$.
The flat universe is drawn at $b = 1$, and the closed ones at $k = 1/\ell^2$ and $b = 1/5$, below the value $2/(3\sqrt{3}) = 0.385$ at which the gas can stay at rest, so that one closed universe recollapses from $a = 0.457$ and another bounces at $a = 0.937$, the positive roots of $a^6 - a^2 + b$.

- Spacetime diagrams: one for each chart. The three flat planes of time and $x$ mark the moment $a^6 = b/2$ at which the expansion starts to accelerate, $ct = 0.549\,\ell$ and $\psi = -0.382$, and the particle and event horizons of the observer at $x = 0$, $|x| = \eta$ and $|x| = \eta_\infty - \eta$ with $\eta(a) = \eta_\infty - \frac{\ell}{a}\,{}_2F_1(\frac{1}{4}, \frac{1}{6}; \frac{7}{6}; -1/a^6)$ and $\eta_\infty = \frac{\ell}{6}B(\frac{1}{12}, \frac{1}{6}) = 2.942\,\ell$.
  The curved chart's plane, mirrored through a comoving observer, holds both closed universes as they expand, with the values $0.457 < a < 0.937$ between them hatched; its edge $r = \ell$ is the equator, where $g^{rr}$ vanishes.
  No Christoffel symbol turns a ray out of any of the four planes, so every curve drawn is a null geodesic, and every ray is held to $\eta \pm x$, or to $\tau \pm \arcsin r$ on the closed plane, with $\tau$ the conformal time from the turn.
  Each ray is measured off the edges where its slope is infinite and integrable, as Friedmann's rays are off the bang: the bang itself, the infinite future of the scalar field's plane, the two turns, and the equator of the closed plane.
- Conformal diagrams: the flat universe by $p, q = \arctan((\eta \mp r)/\ell)$, the part of Minkowski's triangle between the line $\eta = 0$, a spacelike singularity, and the curve $\eta = \eta_\infty$, a spacelike future infinity as de Sitter space has, which meet at $i^0$; once in the curved chart's spherical coordinates at $k = 0$, and once on the plane of $x$ for each flat chart.
  The closed universes fill the strip $0 \le \chi \le \pi$ of the Einstein static universe, $r = \sin\chi$, over the conformal times $6.483$ and $3.573$ of the whole history, the one between two spacelike singularities and the other between two spacelike infinities; the chart covers the expanding half out to the equator.
- Embedding diagram: three movies. The flat universe's is the plane $z = 0$ of the cosmic chart from $ct = 0.1\,\ell$ to $1.5\,\ell$, flat at every moment, with a ring of free particles at rest in the chart at the comoving radius $\ell$, whose proper radius is $a\ell$, and the event horizon of the observer at its centre, whose radius tends to $\ell$; the stretch is the same along every direction, so the ring stays a circle.
  Each closed universe's is the equator $\theta = \pi/2$ of its moments, a sphere of radius $a\ell$, drawn as Friedmann's closed universe is in the near half the chart covers and the far half beyond the equator, from $ct = -0.6\,\ell$ to $0.6\,\ell$ about the greatest radius of one and from $ct = -\ell$ to $\ell$ about the least radius of the other.
  An open slice has $g_{rr} - (d\rho/dr)^2 = -a^2r^2|k|/(1 + |k|r^2) < 0$ at every $r > 0$, so no part of it about its centre is a surface of revolution in flat space, and none is drawn.
  Each flat moment is a line of constant time on the three flat planes and on the four flat conformal views, and each closed moment as the universe expands a line of constant $a$ on the curved chart's plane, which holds no moment of the contraction or of the turn, and a line of constant $\tau$ on its own conformal view; `exceptions/chaplygin_gas.json` records the drawings of other members.
- Curvature figure: both stored scalars of the scale factor chart at $n = 6$ and $b = 1$ against $a$ from $1/4$ to $4$, $R = 3(F + 3/F)/\ell^2$ and $K = 3(5F^2 - 6 + 9/F^2)/\ell^4$, which depend on $a$ alone; both diverge toward the big bang, $R$ is least, $6\sqrt{3}/\ell^2$, at $F = \sqrt{3}$, where the expansion starts to accelerate, $K$ is least at $F^2 = 3/\sqrt{5}$, and both tend to de Sitter space's values.
  Both log scales hold their curves whole.

Every view's text is within the soft 400 characters of the shared count in `view_text.py`.
