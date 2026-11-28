# The Klebanov-Strassler throat: derivation notes

The page holds three charts of two throats of ten dimensions: the smooth one of Igor R. Klebanov and Matthew J. Strassler, "Supergravity and a confining gauge theory: duality cascades and $\chi$SB-resolution of naked singularities", JHEP 08 (2000) 052, hep-th/0007191 (KS), and the singular one of Igor R. Klebanov and Arkady A. Tseytlin, "Gravity duals of supersymmetric $SU(N)\times SU(N+M)$ gauge theories", Nucl. Phys. B 578, 123 (2000), hep-th/0002159 (KT).
The constants of the warp factor and the fluxes are those of Christopher P. Herzog, Klebanov, and Peter Ouyang, hep-th/0205100 (HKO), and the angular form of the smooth metric is that of Ruben Minasian and Dimitrios Tsimpis, hep-th/9911042 (MT).
Equation numbers are those of the fetched texts.
Every chart is in the signature $(-,+,\ldots,+)$; `klebanov_strassler.py` beside this file holds the charts and their checks, and `klebanov_strassler_drawings.py` the drawings.
The angles are those of `klebanov_witten.py`, $(\theta, \phi, \alpha, \beta, \psi)$ for $(\theta_1, \phi_1, \theta_2, \phi_2, \psi)$.

## The charts and their sources

- `deformed`: KS (71) with the deformed conifold of KS (53) and (54),
  $$ds_6^2 = \tfrac{1}{2}\varepsilon^{4/3}K(\tau)\left[\frac{1}{3K^3}\left(d\tau^2 + (g^5)^2\right) + \cosh^2\frac{\tau}{2}\left((g^3)^2 + (g^4)^2\right) + \sinh^2\frac{\tau}{2}\left((g^1)^2 + (g^2)^2\right)\right],\qquad K = \frac{(\sinh2\tau - 2\tau)^{1/3}}{2^{1/3}\sinh\tau}.$$
  With the one-forms of KS (4) written out, $(g^1)^2 + (g^2)^2$ and $(g^3)^2 + (g^4)^2$ are each half of the two round spheres minus or plus the cross terms, so the bracket becomes the one MT write in (4.15), (4.18), and (4.35): $\frac{\cosh\tau}{2}$ times the two spheres plus $\cos\psi\,(d\theta\,d\alpha - \sin\theta\sin\alpha\,d\phi\,d\beta) + \sin\psi\,(\sin\theta\,d\phi\,d\alpha + \sin\alpha\,d\theta\,d\beta)$.
  The page writes $\ell = \varepsilon^{2/3}$, a length, and $\kappa$ for $K$, since $K$ is the Kretschmann scalar.
- `klebanov_tseytlin`: KT (6.10) and (6.11) with $b_0 = 0$, as KS (38) and (39), $h = L^4\ln(r/r_s)/r^4$ and $L^2 = 9g_sM\alpha'/(2\sqrt{2})$, HKO (55); the page writes $w = \ln(r/r_s)$.
- `klebanov_tseytlin_u`: KT section 5, (4.23) and (5.1) to (5.7): $e^{6q} = a_1P^{6/5}(u - u_s)^{3/5}$, $a_1 = (5/12)^{3/5}$, $ds^2 = e^{-5q}du^2 + e^{2A - 5q}dx^2 + e^{3q}ds_{T^{1,1}}^2$, in units in which their $L$ is 1.
  $u_s$ is an origin and is set to 0.
  Equating $e^{3q}$ with $L^2w^{1/2}$ and $e^{-5q}du^2$ with $L^2w^{1/2}dw^2$ fixes $P = 2L^2$ and $u - u_s = \frac{3}{5}L^{8/3}w^{5/3}$, so the pure number $u$ of the page is $(u - u_s)/L^{8/3}$, $w = (5u/3)^{3/5}$, and $8a_1P^{-4/5}(u - u_s)^{3/5}$ is $2w$, as $e^{2A - 5q} = h^{-1/2}$ wants.

The radius $\rho$ in which MT write (4.35), $\rho^2 = \varepsilon^2\cosh\tau$, and the resolved conifold are coordinates and metrics of the six dimensions alone, and no fetched source writes the throat in them, so neither is a chart.
The poles of $\theta$ and $\alpha$ are those of the two 2-spheres, and the smooth metric is not diagonal in any of the sourced angles.

## The warp factor

KS (90) and HKO (114), (115): $h = 2^{2/3}(g_sM\alpha')^2\varepsilon^{-8/3}I(\tau)$, with
$$I(\tau) = \int_\tau^\infty\frac{x\coth x - 1}{\sinh^2x}(\sinh2x - 2x)^{1/3}dx.$$
KS write that the integral is in no elementary or well known special function, so the chart holds $h$ as a function of $\tau$ and no component assumes its integral.
$I(0) = 0.718049781$, and $I \to 3\cdot2^{-1/3}(\tau - \frac{1}{4})e^{-4\tau/3}$, HKO (117), which Simpson's rule reproduces to two parts in a million at $\tau = 10$.
On the solution $h' = -2^{2/3}(g_sM\alpha')^2\ell^{-4}\,2^{1/3}\kappa\sinh\tau\,(1 - \kappa^3\cosh\tau)$, since $1 - \kappa^3\cosh\tau = (\tau\coth\tau - 1)/\sinh^2\tau$.
$\kappa$ is held with the slope $2/(3\kappa^2\sinh\tau) - \kappa\coth\tau$, so every printed value is rational in $\kappa$.

## The equations and the fluxes

Type IIB supergravity with a constant dilaton and no axion, KS (72) and after, in the form checked here:
$$R_{\mu\nu} = \tfrac{g_s^2}{96}F_{\mu\cdots}F_\nu{}^{\cdots} + \tfrac{1}{4}\left(H_{\mu\alpha\beta}H_\nu{}^{\alpha\beta} + g_s^2F_{\mu\alpha\beta}F_\nu{}^{\alpha\beta}\right) - \tfrac{1}{48}g_{\mu\nu}\left(H^2 + g_s^2F^2\right),$$
with the self dual 5-form in the first term.
A constant dilaton asks for $H^2 = g_s^2F^2$ and a constant axion for $F\cdot H = 0$, and both hold.
The smooth fluxes are HKO (103) to (108), and the singular ones HKO (39) to (42) and (52), $F_3 = \frac{M\alpha'}{2}\omega_3$, $H_3 = \frac{3g_sM\alpha'}{2r}dr\wedge\omega_2$, with the 5-form $d(h^{-1})\wedge dx^0\wedge dx^1\wedge dx^2\wedge dx^3$ and its dual.
The flux of the 5-form through $T^{1,1}$ is proportional to $-r^5h' = L^4(4w - 1)$, so it vanishes at $w = \frac{1}{4}$ and is negative inside; $g_{tt} = -h^{-1/2}$ has its extremum at the same radius, where the pull of gravity turns outward.

## The curvature

For $h^{-1/2}\eta + h^{1/2}g_6$ with $g_6$ Ricci flat, $R = -\frac{1}{2}h^{-3/2}\nabla_6^2h$, KT (6.13): $2/(L^2w^{3/2})$ in the singular throat, and $R = (H^2 + g_s^2F^2)/24$ in both.
Far up the throat the stored $K$ tends to $176/(L^4w)$, that of anti-de Sitter space of five dimensions times $T^{1,1}$ at the radius $Lw^{1/4}$.
At the tip of the smooth throat, in units of $g_sM\alpha'$, $R = 3.29$ and $K = 128$, and both fall up the throat.

## The checks

Each chart is checked apart from its printed tensors, in `klebanov_strassler.chart_check`, at three points and with no symbolic simplification.

- All three: the metric against KS's one-forms, or KT's line element, slot by slot; $R_{\mu\nu}$ against the fluxes to a part in $10^9$; $H^2 = g_s^2F^2$ and $F\cdot H = 0$; the slope of the held name.
- `deformed`: with $h$ a constant the Ricci tensor vanishes, so the six dimensions are Ricci flat; the Einstein equations at $g_s = 1$, $M\alpha' = 2$, and $\varepsilon = 1$ with the integral evaluated in thirty digits.
- `klebanov_tseytlin` and `klebanov_tseytlin_u`: KT (6.13), and the second is the first pulled back.

The geometry is built with the slope of the held name written out after every product, as the checker builds it, since a second derivative left standing made each value several times longer.
The smooth chart's values come back from the checker in $e^\tau$; `in_hyperbolic` writes each in $\sinh\tau$ and $\cosh\tau$, with the trigonometric squares and the slopes of $h$ whichever way prints shortest, and the Kretschmann scalar is written by powers of $h$ and read back.
It has 1060 components of the Riemann tensor with its first index raised and 940 with every index lowered; none is dropped.

## The drawings

The smooth throat is drawn at $\ell = 1$ and $g_sM\alpha' = \ell^2$, where $h = 2^{2/3}I$, and the singular one at $L = r_s = 1$.
$I$ and $\kappa$ are evaluated by series near the tip, and the integrals by Gauss's rule on a table; at seven values of $\tau$ from $0$ to $12$ the table's $I$ agrees with the integral in thirty digits to a part in $10^{14}$.

- Spacetime diagrams: one for each chart.
  The plane of the smooth throat is drawn through the tip, since $\kappa$ and $h$ are even in $\tau$ and the radial direction runs on through $\tau = 0$ to the opposite point of the 2-sphere that shrinks there.
  Every other coordinate is held fixed, at $\theta = \alpha = \pi/2$ and $\phi = \beta = \psi = 0$; the plane is totally geodesic, since the metric has no cross term with $\tau$ or $t$ and $g_{tt}$ and $g_{\tau\tau}$ depend on the radius alone.
- Conformal diagrams: on that plane each metric is $h^{-1/2}(-c^2dt^2 + d\zeta^2)$, and $\zeta$ has a finite range, so each plane is a strip.
  The smooth one runs from the regular tip to the timelike boundary at $\zeta = 3.00272\,g_sM\alpha'/\ell$, and the singular one from the timelike singularity to the boundary at $\zeta = \frac{\sqrt{\pi}}{2}L^2/r_s$, $\zeta = (L^2/r_s)\int_0^w\sqrt{w}\,e^{-w}dw$.
  The chart of $u$ covers the same plane as the chart of $r$, whose strip is drawn once.
- Embedding diagrams, at $t = 0$.
  The circle of $\psi$ on the smooth throat, $\psi = 2\varphi$, has the radius $2A$ with $A = h^{1/4}\ell/(\sqrt{6}\,\kappa)$, and $A\,d\tau$ is the distance along the throat, so $dz^2 = (A^2 - 4A'^2)d\tau^2$, positive everywhere drawn, and $A'(0) = 0$: the circle at the tip is a great circle of the 3-sphere of radius $0.966\,\ell$, and the surface runs on through it to the opposite points of the 2-sphere.
  The great circle $\theta = \alpha = \pi/2$, $\psi = \pi$, $\beta = -\phi$ of the 2-sphere that shrinks has the radius $h^{1/4}\ell\kappa^{1/2}\sinh(\tau/2)$, which is the distance to the tip to first order, so the surface is a smooth cap.
  The circle of $\psi$ on the singular throat has the radius $\frac{2}{3}Lw^{1/4}$ and the distance $Lw^{1/4}dw$, so $dz^2 = L^2w^{1/2}\left(1 - 1/(36w^2)\right)dw^2$; flat space holds it for $w \ge \frac{1}{6}$, and nearer the singularity its circles grow faster than the distance along the throat.
- Curvature figure: both stored scalars of the smooth throat against $\tau$ in units of $g_sM\alpha'$, beside the stored scalars of the singular throat at $r = r_se^{(\tau - 1/4)/3}$, HKO (100)'s radius with $r_s = 3^{1/2}2^{-5/6}e^{1/12}\ell = 1.05656\,\ell$, the value at which the two warp factors agree far up the throat.
  The smooth scalars are evaluated in forty digits, since near the tip they are differences of terms that grow as $\sinh^{-4}\tau$, and are drawn from $\tau = 0.02$.

Nothing is left out: every chart has a spacetime diagram, and each of the two throats its conformal diagram, its embedding diagrams, and its curvature.

The three charts printed in 6, 7, and 423 seconds on 28 November 2026, most of the last in the 1060 and the 940 components of the Riemann and Weyl tensors read back one by one.
