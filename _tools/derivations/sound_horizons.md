# Sound horizons in a condensate and in a water tank

The charts are the metrics that sound obeys in the flows of Garay, Anglin, Cirac, and Zoller, Phys. Rev. Lett. 85, 4643 (2000), gr-qc/0002015, and Phys. Rev. A 63, 023611 (2001), gr-qc/0005131, and that long waves obey on the shallow water of Schützhold and Unruh, Phys. Rev. D 66, 044019 (2002), gr-qc/0205099.
None solves a field equation of gravity: each is algebra on a flow.
They are written and checked by `sound_horizons.py`, and the drawings by `sound_horizons_drawings.py`, both beside this file.

## The metrics and their flows

A flow has a velocity $\mathbf v$, a local speed of the waves $c_s$, and a density $\rho$, or a depth $h$ for water.
Linearised, the continuity equation and Bernoulli's law read $\partial_a(f^{ab}\partial_b\varphi) = 0$ with $f^{00} = -\rho/c_s^2$, $f^{0i} = -\rho v^i/c_s^2$ and $f^{ij} = \rho(h^{ij} - v^iv^j/c_s^2)$ times the volume of space, $h^{ij}$ the inverse metric of the laboratory's space.
With $\sqrt{-g}\,g^{ab} = f^{ab}$ the metric is $(\rho/c_s)[-(c_s^2 - v^2)dt^2 - 2\mathbf v\cdot d\mathbf x\,dt + d\mathbf x^2]$ in three dimensions of space, Barceló, Liberati, and Visser's equation 47, gr-qc/0011026, and $(h/g)[\ldots]$ in the two of shallow water, where $c_s^2 = gh$.
On a line $\sqrt{-g}\,g^{ab}$ does not change with the conformal factor, so the wave equation fixes none, as Barceló, Liberati, Sonego, and Visser say in their section 2, gr-qc/0408022, and Garay and coauthors write their metric "up to a conformal factor".

Every chart has $c$ the speed of the waves at a reference place of its flow, so that each component is a pure number, or a length for an angle.
In a condensate $c_s^2$ goes as the density and on shallow water as the depth, so the ring, the condensate and the channel share $-(X - \beta^2/X^2)c^2dt^2 - (2\beta/X)c\,dt\,dx + dx^2$ up to their factors, 1, $\sqrt X$ and $X$.

- The ring: $\rho \propto X = 1 + b\cos\theta$, $c_s = c\sqrt X$, $v = \beta c/X$.
  Garay and coauthors have $c_s^2 = UX/2\pi$ and $v = w\sqrt{1 - b^2}/X$ in units of $\hbar/mR^2$ per radian, so $c = (\hbar/mR)\sqrt{U/2\pi}$ and $\beta = w\sqrt{2\pi(1 - b^2)/U}$.
  The horizons are $X = \beta^{2/3}$, where $\cos\theta = (\beta^{2/3} - 1)/b$, and there are two for $(1 - b)^{3/2} < \beta < (1 + b)^{3/2}$.
  The surface gravity is $\kappa = \tfrac32(c/R)\,b|\sin\theta_h|\,\beta^{-1/3}$ at both, $\Gamma^t{}_{tt} = \kappa$ at the black hole horizon and $-\kappa$ at the white hole horizon.
- The static time of the ring: $d\tau = dt + v\,dx/(c_s^2 - v^2)$, Barceló and coauthors' 3.8 with their 3.10.
- The sink: $c_s = cs$ and $v = -\beta c/s^2$ in the rise, $s = 1 + (\sigma - 1)(x - L)/\epsilon$.
  Garay and coauthors print the rise as $c_0[1 + (\sigma - 1)x/\epsilon]$, which meets the uniform parts with $x$ measured from $L$; the page has it so.
  The horizon is $s = \beta^{1/3}$ for $1 < \beta < \sigma^3$, with $\kappa = 3c(\sigma - 1)/\epsilon$, and $R = 24\beta^2(\sigma - 1)^2/(\epsilon^2s^8)$.
- The tank: the bottom lies at $-F/r^2$, $F = (A^2 + B^2)/2g$, so that Bernoulli's law holds with the depth, measured across the water, $H$ at every $r$.
  A step along the bottom is $\gamma\,dr$ with $\gamma^2 = 1 + f'^2 = 1 + (A^2 + B^2)^2H^2/(c^4r^6)$, the force of gravity across the water is $g/\gamma$, and $c_s^2 = c^2/\gamma$.
  Continuity gives $v^r = A/(\gamma r)$ and the flow is irrotational with $v^\phi = B/r^2$; the term of the bottom's curvature in their equation 33 is neglected, as in their article.
  The horizon is $c^2r^2 = A^2\gamma$ and the ergosurface $c^2r^2 = (A^2 + B^2)\gamma$, each one circle since $r^2/\gamma$ grows with $r$, and $\kappa = c(5\gamma^2 - 3)/(2\gamma^{7/2}r)$ on the horizon, which is $c^2/|A|$ at $H = 0$.
  At $H \to 0$ with $c$ fixed, $\gamma = 1$, and the metric is the draining bathtub's with the same $A$ and $B$.
- The flat bottom: $v^2 = 2g(H - h)$ and $rhv = AH$, so $r = |A|H/\left(hc\sqrt{2(1 - h/H)}\right)$, the cubic of Richartz and coauthors' equation 21, 1411.1662, at no swirl.
  $dr/dh = r(3h - 2H)/(2h(H - h))$, so $r$ is least at $h = 2H/3$, where $v = c_s$.
  The scalars go as $(3h - 2H)^{-3}$ and $(3h - 2H)^{-6}$ there, and both families of rays meet the circle $h = 2H/3$ at finite $t$.

Schützhold and Unruh print $F = (C^2 + L^2)/g$ after their equation 48, as follows from their 46, which lacks the $1/2$ of their Bernoulli equations 3 and 48.
Equation 48 with that $1/2$ gives $F = (C^2 + L^2)/2g$, which agrees with the remark after their equation 40 that the bottom at the ergosphere lies half the depth lower than far away.
The page takes the factor of 2.

Their $C$ and $L$ are the $A$ and $B$ of the draining bathtub's page, and their line elements are divided by the constant $H/g$ so that $ds$ is a length.

## The charts and their sources

- `ring`, $(t, \theta)$: Garay and coauthors 2000, the display after their equation 1, with its units back in.
- `ring_static`, $(\tau, \theta)$: the same with the time of Barceló and coauthors 2004, equations 3.8 and 3.10.
- `sink`, $(t, x)$: Garay and coauthors 2001, section IV A.
- `condensate`, $(t, x, y, z)$: Barceló, Liberati, and Visser 2001, equation 47, for a flow along one line.
- `channel`, $(t, x, y)$: Schützhold and Unruh's equation 38 with their 30 in one dimension, as Euvé and coauthors' equation 1, 1806.05539.
- `tank`, $(t, r, \phi)$: Schützhold and Unruh's equation 49.
- `flat_bottom`, $(t, h, \phi)$: Schützhold and Unruh's equations 44 to 48 with $f = 0$ and no swirl.

The flows of Barceló and coauthors 2004 have one speed of sound everywhere and are not charted; the ring of Jain and coauthors is known to first order in the bumps of its trap and is not charted.

## How the charts print

The ring holds $X$, the sink $s$ and the tank $\gamma$, each with its first derivative in `RATES`, $\partial_r\gamma = -3(\gamma^2 - 1)/(r\gamma)$ the last, so every value is a rational function of the names.
The condensate and the channel leave $X(x)$ and $h(x)$ free.
On 2026-11-28 the seven charts printed in 6 seconds together, and `verify_metrics.py` checked them in 4.

## The checks

`chart_check` holds every chart at five points in forty digits, from the flow alone, which `flow` writes with no use of the line element.

- The published metric is the metric of the flow, pulled back for the two charts whose coordinates are not the laboratory's.
- $\sqrt{-g}\,g^{ab}$ is the operator of the linearised continuity equation and Bernoulli's law, with its conformal factor on the charts of three and four dimensions and up to $\rho/c_s$ on a line.
- The flux through the flow does not change along it, and Bernoulli's law holds for the tank and the flat bottom.
- $\xi^a\nabla_a\xi^b = \kappa\xi^b$ on the horizons of the ring, the sink and the tank, with $\kappa$ as above.
- A control, the flow turned around, that has to fail.
- Wrong line elements run once by hand on 2026-11-28, each refused: $3\beta R/X$ for $2\beta R/X$, $X^3 - 2\beta^2$ for $X^3 - \beta^2$, $2\beta/s^3$ for $2\beta/s^2$, the factor $X$ for $\sqrt X$, $h^2/H^2$ for $h/H$, $\gamma^2dr$ for $\gamma\,dr$, and $2h - H$ for $3h - 2H$.

## The drawings

Four kinds are drawn, so nothing is in a `NOT_DRAWN` table.

- The ring is drawn at $b = 1/2$ and $\beta = 1$, where $X = 1$ on both horizons, $\theta = \pm\pi/2$, and $\kappa = 3c/4R$.
  Its plane and the plane of the static time run over one turn with the edges one line; the static plane takes the future from the rays that run with the flow, since $\tau$ is no time in the fast part.
- The sink is drawn at $L = \epsilon$, $\sigma = 2$ and $\beta = 27/8$, with the horizon $x = 3L/2$ in the middle of the rise.
- The condensate and the channel declare a profile: $X = 1 - \tanh(x/\ell)/2$ with $\beta = 1$, one black hole horizon at $x = 0$, and $h/H = 1 - e^{-x^2/\ell^2}/2$ with $\beta = 3/5$, a black hole horizon and a white hole horizon at $x = \mp0.741\,\ell$.
- The tank is drawn at $B = \sqrt3\,|A|$, the swirl of the bathtub's drawings, and $H = |A|/8c$, so $\gamma^2 = 1 + 1/4r^6$ in units of $|A|/c$, with the horizon at $1.045$ and the ergosurface at $2.002$.
  Its plane has $\phi$ divided out, as the bathtub's has.
- The flat bottom is drawn against $3h/H$ and $c^2t/8|A|$, which brings its plane near 1:1.

The conformal diagrams take the two labels of the rays, $u$ constant along the sound that runs with the flow and $w$ along the sound that runs against it.
Where the flow is at the surface gravity $\kappa$ of its horizons, $e^{-\kappa w}$ signed by the side is analytic across a black hole horizon and its reciprocal across a white hole horizon, so one coordinate runs on through both, and the ring's blocks repeat without end in it; one turn is drawn, whose two edges are one white hole horizon, with $u$ shifted by $\int d\theta\,X/(X^{3/2} + \beta)$.
Barceló and coauthors draw the same diagrams, figures 29 and 30, for one speed of sound everywhere.
The sink's uniform flow is drawn on both sides of the rise, down to the beam at $x = 0$, a spacelike line.
On the tank $r \to 0$ is reached at infinite $t$, where the two labels differ by a constant, so it is a spacelike line too; a radial ray has $d\lambda = \gamma^{3/2}dr$ along it, which is infinite there, and the scalars vanish as $r^2$ and $r^4$, so it is drawn as a boundary and not as a singularity.
The circles $h = 2H/3$ of the flat bottom are met at finite $t$ by both families, so they are a timelike line, where the curvature diverges.

The embedding diagram has two views.

- The ring: a moment of the ring is a circle and bounds no surface of its own, so the surface is the slow part of the ring with the static time turned to imaginary values, $\tau = -i\phi/\kappa$ in units of $R/c$, as Witten's black hole is drawn.
  Both horizons have one surface gravity, so one period closes the surface smoothly at both: $|d\rho/ds| = b|\sin\theta|(1 + 2\beta^2/X^3)/(2\kappa\sqrt X)$, which is one at the horizons and less between them.
  Its meridian is the moment $\tau = 0$, drawn on the ring's planes and conformal diagrams.
- The tank: the moment $t = 0$, $\gamma^3dr^2 + \gamma r^2d\phi^2$, from $r = 0.4$ to $3$ in units of $|A|/c$.
  $z'^2 = \gamma^3 - (3 - \gamma^2)^2/(4\gamma^3) > 0$ at every $r$, and the circles are shortest at $\gamma^2 = 3$, $r = 0.707$.

A moment of the flat bottom, $(h/H)(dr^2 + r^2d\phi^2)$, has circles that grow faster than the distance out to them, $(2h - H)/(3h - 2H) > 1$, at every depth, so no surface of revolution in flat space has its metric.
A moment of the sink is a line, and a moment of the condensate or the channel has no circle.
The ring and the tank are two flows, so each marks its own moment alone, and the other four flows mark none, as `exceptions/sound_horizons.json` says.

The curvature figure draws the stored $K$ and $R$ of each chart at the parameters above, the ring's and the sink's with $K = R^2$.

## The tags

`metric_tags.py` finds the charts stationary, and static from the chart in $\tau$, and the page has charts of two, three and four dimensions.
