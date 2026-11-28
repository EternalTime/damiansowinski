# The supersymmetric black hole of anti-de Sitter space in five dimensions

The hole Gutowski and Reall found in minimal gauged supergravity of five dimensions, J. High Energy Phys. 02, 006 (2004), hep-th/0401042.
The charts are written and checked by `gutowski_reall.py`, and the drawings by `gutowski_reall_drawings.py`, both beside this file.

## The charts and their sources

Every chart is in the signature $(-,+,+,+,+)$ and holds the radius $L$ of anti-de Sitter space, the article's $\ell$.
The hole's other parameter is the radius $R_0$ of its horizon.
Equation labels are those of the article's TeX source unless another is named.

- `gutowski_reall`, coordinates $(t, R, \theta, \phi, \psi)$, is eqn:metricasympads, with $\phi$ for the article's $\phi'$: static at infinity, with $U$, $\Lambda$ and $\Omega$ as there.
- `corotating`, the same coordinates with the article's $\phi = \phi' - 2\epsilon t/\ell$, is eqn:fullsol: $\partial_t$ is the Killing vector built from the Killing spinor.
- `kahler`, coordinates $(t, r, \theta, \phi, \psi)$, has the time and angles of the corotating chart and the radius of the Kähler base of Lucietti and Ovchinnikov, arXiv:2105.08542, their eqn GRBH, with $h = dr^2/V + \frac{r^2}{4}(\sigma_1^2 + \sigma_2^2 + V\sigma_3^2)$.
  Their $\alpha = \frac12\sqrt{1 + 3R_0^2/L^2}$, so $V = 4\alpha^2 + r^2/L^2 = 1 + (r^2 + 3R_0^2)/L^2$, $f = r^2/(r^2 + R_0^2)$, and $\Psi = -\omega_3$.
  Gutowski and Reall's own radius of the base, $\rho$ of their section 4.1, is $r = 2\alpha L\sinh(\rho/L)$; their $f$, $\Psi$, $a$ and $b$ in $\rho$ become these.
  The chart in $\rho$ passed the check below and printed to the Weyl tensor in 4 min 55 s, where the print was stopped by hand; the chart in $r$ is rational and prints in 7 s, and is the one published.
- `ingoing`, coordinates $(u, R, \theta, \tilde\phi, \psi)$, is their section 4.3 with the radius $R$ in place of their affine $r$, $dr = dR/\sqrt\Lambda$: $c\,dt = c\,du - \sqrt\Lambda\,dR/U$ and $d\phi = d\tilde\phi - 4f^2\Psi\,dR/(R^2U\sqrt\Lambda)$.
- `near_horizon`, coordinates $(u, r, \theta, \phi, \psi)$, is eqn:sol3 with $\phi$ and $\psi$ reversed, so that it is the limit of the ingoing chart with the sign of rotation the other charts have; $k = \sqrt{\Delta^2 - 3/L^2} = 2/R_0$.
- `nil`, coordinates $(t, S, x, y, z)$, is eqn:limit, the limit $R_0 \to \infty$, whose horizon is the group Nil.

Every chart takes the article's $\epsilon = 1$.
$\epsilon = -1$ is the same metric and potential with $(\phi, \psi)$ reversed, and with $(x, y, z)$ reversed in the last chart.
Chong, Cvetič, Lü and Pope's hole with two spins and the hole with three charges have no chart: their field equations were not checked.

Units: $t$ and $u$ are times, $R$, $r$, $x$, $y$ and $z$ lengths, $S$ and the angles pure numbers, $\Delta$ and $k$ inverse lengths.

## The checks

`check_chart` holds every chart at points, in forty digits: the first two and the ingoing chart at two holes, $(R_0, L) = (7/10, 13/10)$ and $(8/5, 4/5)$, three radii, one of them inside the horizon, and two triples of angles off the axes; the Kähler chart at the two radii outside; the geometry next to the horizon at two $(\Delta, L)$, two $r$ of opposite sign and two triples; the last chart at two $L$ and two $S$.

- Every chart solves the article's equations with the potential the article gives: $R_{\mu\nu} = 2F_{\mu\alpha}F_\nu{}^\alpha - \frac13g_{\mu\nu}(F^2 + 12/L^2)$ and $\sqrt{-g}\,\nabla_aF^{ab} = \pm\frac{1}{2\sqrt3}\varepsilon^{bcdef}F_{cd}F_{ef}$, with one sign at every event of a chart.
  With $\varepsilon^{01234} = 1$ in the chart's own order of coordinates the sign is $-$ in the five charts with angles and $+$ in $(t, S, x, y, z)$, which is $\epsilon^{tR\theta\psi\phi} > 0$ and $\epsilon^{tSxyz} > 0$ with the $+$ sign of the page.
  The check refuses if the Chern-Simons source vanished at every event.
- The corotating chart is the static one pulled back along $\phi \to \phi + 2t/L$, the Kähler chart the corotating one along $R^2 = r^2 + R_0^2$, and the ingoing chart the corotating one along the two differentials above.
- The geometry next to the horizon is the limit of the ingoing chart at $R = R_0 + \sqrt{\Lambda(R_0)}\,\varepsilon r$ and $u/\varepsilon$ with $\Delta^2 = 3/L^2 + 4/R_0^2$, and the last chart the limit of the corotating one at $R_0 = 1/\varepsilon$, each by Richardson's extrapolation to $\varepsilon = 0$ to $10^{-12}$.
- Wrong values run once by hand on 2026-11-28, each refused: $5/2$ for the $3/2$ of $\Omega$, $5$ for the $4$ of the last term of $\Lambda$ in the corotating chart, $1/4$ for the $3/4$ of $\Psi$ in the Kähler chart, $1$ for the $2$ of the $du\,dR$ term, $5$ for the $6$ of the geometry next to the horizon, $5/\sqrt3$ for the $4/\sqrt3$ of the last chart, and in each of the six charts the potential scaled by $11/10$ and its magnetic part reversed.

The printed scalars agree: $R$ and $K$ are one function of $R$ in the static, corotating and ingoing charts, and of $r^2 + R_0^2$ in the Kähler chart.
At the horizon of the hole $R_0 = L$ they are $-23/L^2$ and $449/2L^4$, the values of the geometry next to the horizon at $\Delta^2 = 7/L^2$.

## The drawings

Every drawing takes $R_0 = L$: the horizon is $R = L$, the radius where the Hopf circles are null is $R_* = 0.4866\,L$, the real root of $4x^3 + 4x - 1$ with $x = (R/L)^2$, and $\Delta = \sqrt7/L$ next to the horizon.

- The planes of time and radius are drawn with the Hopf fibre divided out, as BMPV's are: on the static and Kähler charts at $\theta = \pi/2$, $\psi = 0$ with $\phi$ divided out, on the ingoing chart with $\tilde\phi$, next to the horizon with $\phi$, and on the last chart at $x = y = 0$ with $z$.
  The quotient metric of the first three is $-(U/\Lambda)\,c^2dt^2 + dR^2/U$, positive definite inside $R_*$, so each box of $R$ starts at $R = 0.5\,L$.
- The corotating chart draws no plane of its own: its plane of $t$ and $R$ with the fibre divided out is the static chart's, the same radius and time.
- The tortoise coordinate is the shift of the ingoing time, $c\,du = c\,dt + dr_*$, $dr_*/dR = \sqrt\Lambda/U$, zero on the conformal boundary.
  In $x$ it is $\int h\,dx/(4(x - 1)^2)$, $h = \sqrt{4x^3 + 4x - 1}/(x + 3)$, $h(1) = \sqrt7/4$ and $h'(1) = \frac{25}{28}h(1)$; the double and simple poles at $x = 1$ are integrated in closed form below $x = 4$, the rest by quadrature, and beyond $x = 4$ the integral is taken in $x^{-1/2}$.
  Between $R_*$ and the horizon it is measured from $R_*$, so that $R_*$ is a straight line of the conformal diagram.
- The conformal diagram is the quotient plane of $R > R_*$, $p = \arctan(ct - r_*)$ and $q = \arctan(ct + r_*)$ outside, and $p$ shifted by $\pi$ inside; the exterior, the region inside it, and the halves of the next ones are drawn, in two views, one for what the static chart covers and one for what the ingoing chart covers.
  The conformal boundary is the line $X = 0$ and $R_*$ the line $X = -\pi$.
  The null geodesic drawn has no angular momentum: it turns back at $R_*$, as the article's section 4.3 finds, and reaches the boundary of the next exterior.
- The embedding diagram is the moment $t = 0$ of the static chart at $\theta = 0$, with $\phi$ and $\psi$ turning together, which is the Hopf circle there: $dR^2/U + R^2\Lambda\,d\psi^2$.
  The throat is infinitely long, $g_{RR}$ growing as $1/(R - R_0)^2$, and is drawn from $R = 1.01\,L$, its circles closing on $\sqrt7L/2$.
  The surface lies level at $R = 1.5033\,L$, a root of $(2x^3 - 2x + 1)^2(x - 1)^2(x + 3) = x^5(4x^3 + 4x - 1)$; beyond it the circles grow faster than the distance and the surface is drawn in three dimensional Minkowski space, to $R = 2.5\,L$.
- The curvature figure is the published $K$ and $R$ of the ingoing chart against $R$, from $0.5\,L$ to $3L$: $K$ has a minimum of $13.1/L^4$ at $R = 1.14\,L$ and a maximum of $46.4/L^4$ at $1.56\,L$, and far out $K \to 40/L^4$ and the Ricci scalar tends to $-20/L^2$.
- The moment $t = 0$ is drawn on the static chart along $t = 0$, on the Kähler chart along $r = \sqrt{R^2 - R_0^2}$, on the ingoing chart along $cu = r_*(R)$, and on the conformal diagram; the geometry next to the horizon and the last chart are other geometries than the one embedded.
