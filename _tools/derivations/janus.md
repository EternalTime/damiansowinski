# Janus: derivation notes

Anti-de Sitter space of $d + 1$ dimensions sliced by anti-de Sitter space of $d$ dimensions, $ds^2 = dr^2 + f\,ds^2_{AdS_d}$ with the slices of radius $L$, and a massless dilaton.
The page normalizes the field equations as $R_{ab} = -(d/L^2)g_{ab} + \partial_a\phi\,\partial_b\phi$ and $\nabla^a\partial_a\phi = 0$, the form of Bak, Kim, Yi, and Yoon (2006.11717, eq. (2.2)) and of Bak, Gutperle, and Hirano (hep-th/0701108).
The wave equation gives $\partial_r(f^{d/2}\partial_r\phi) = 0$, so $\partial_r\phi = \gamma/(Lf^{d/2})$, which defines $\gamma$ on every chart: at a slice of radius $L$, where $f = 1$, the dilaton changes at the rate $\gamma/L$.

## The charts

- `five_dimensions`: Papadimitriou and Skenderis (hep-th/0407071), eqs. (4.5) to (4.10) at $d = 4$, with their $l = 1$ restored as $L$ and $u = e^{-2A} = 1/f$.
  Their $b = c^2\kappa^2/(d(d - 1))$ is $\gamma^2/12$ here, so $4u^2(1 - u + bu^4) = u^2(12 - 12u + \gamma^2u^4)/3$, and their bound (4.7), $b < (1/4)(3/4)^3 = 27/256$, is $\gamma < 9/8$.
  The chart covers one half, $0 < u \le u_0$, with $u_0$ the smallest positive root of $12 - 12u + \gamma^2u^4$; the other half is a second copy with the opposite sign of $d\phi/du = -\sqrt{3}\gamma u/\sqrt{12 - 12u + \gamma^2u^4}$.
  The slices are anti-de Sitter space of four dimensions in its Poincaré chart, so the two halves of the boundary are the two copies' $u \to 0$, each a half space $z > 0$ of Minkowski space up to a conformal factor, and they meet at the interface $z \to 0$.
- `poincare`, `global`: the solution of three dimensions in closed form, Freedman, Núñez, Schnabl, and Skenderis (hep-th/0312055, app. B) and Bak, Gutperle, and Hirano (hep-th/0701108, eqs. (2.20) to (2.22)), $f = \frac12(1 + \sqrt{1 - 2\gamma^2}\cosh(2r/L))$, $\phi = \frac{1}{\sqrt2}\ln\frac{1 + \sqrt{1 - 2\gamma^2} + \sqrt2\gamma\tanh(r/L)}{1 + \sqrt{1 - 2\gamma^2} - \sqrt2\gamma\tanh(r/L)}$, over the Poincaré and the global chart of the slices; the global chart is Bak, Kim, Yi, and Yoon's eqs. (2.3) to (2.5) with their $\lambda$ written $\psi$, since $\lambda$ is the affine parameter of the geodesic equations.
- `static_black_hole`: Bak, Kim, Yi, and Yoon's eqs. (2.9) and (2.10), the slices written as the black hole of anti-de Sitter space of two dimensions, their horizon size $L$ written $r_0$ since $L$ is the radius here; the static black hole is Bak, Gutperle, and Janik's (1109.2736).
  At $\gamma = 0$ it is the planar black hole of anti-de Sitter space of three dimensions with its horizon at $r_0$, through their (2.12) and (2.13), which `janus._static_btz` checks.
- `black_hole`: Bak, Gutperle, and Hirano's eq. (4.13), the slices $-d\tau^2 + r_0^2\cos^2\tau\,d\theta^2$ with $\theta$ periodic and $\tau = ct/L$; at $\gamma = 0$ the circle of the horizon at $r = 0$, $t = 0$ has the length $2\pi r_0$, Kawamoto, Maeda, Nakamura, and Takayanagi's (2502.03531) eqs. (4.7) and (4.9).

The charts of three dimensions hold $f$ and $h = \sqrt{1 - 2\gamma^2}\sinh(2r/L)$ as functions of $r$, $\partial_rf = h/L$ and $\partial_rh = 2(2f - 1)/L$, bound by $h^2 = 4f^2 - 4f + 2\gamma^2$, and every printed value is reduced by that relation, which makes the scalars $R = (\gamma^2 - 6f^2)/(L^2f^2)$ and $K = (3\gamma^4 - 4\gamma^2f^2 + 12f^4)/(L^4f^4)$ on all four charts.
`verify_metrics.py` writes the two names out in full, where the relation holds by itself, so `janus.HELD` is registered there without its rates.

## The checks (janus.chart_check)

At points, in thirty digits and with $c = 3/2$ so that a lost $c$ is caught: the field equations with the source's dilaton, and the same with a dilaton a tenth steeper, which must fail; the slices as anti-de Sitter space of one dimension fewer and radius $L$; $\gamma = 0$ as anti-de Sitter space of the full dimension; in three dimensions the boundary values $\pm\frac{1}{\sqrt2}\operatorname{arctanh}(\sqrt2\gamma)$, the rate $\gamma/(Lf)$, $f = 1/2$ at $\gamma^2 = 1/2$ (the product of a line and anti-de Sitter space of two dimensions, Karch, Luo, and Sun, 2107.02165) and the Ricci scalar; in five dimensions $u_0 \ge 1$ for $\gamma < 9/8$ and no positive root just above $9/8$.

## The drawings

Every drawing is in units of $L$, the three dimensional charts at $\gamma = 3/5$, so $\sqrt{1 - 2\gamma^2} = 0.529$, and the black holes at $r_0 = L$; the five dimensional chart at $\gamma = 1$, $u_0 = 1.141$.

- Spacetime diagrams, one per chart. Each plane at $r = 0$ is totally geodesic, since $h = 0$ there, and so is the global chart's plane $\psi = 0$ and the black hole's $\theta = 0$. The Poincaré chart is drawn in $t$ and $x$ at $r = 0$, to show the interface $x = 0$; the global chart in $t$ and $r$, where a ray crosses between the two halves of the boundary in the time $2\mu_0L/c = 3.93L/c$; the static black hole in $t$ and $w$ at $r = 0$, to show its horizon; the black hole changing in time in $t$ and $r$, between its two boundaries. The five dimensional chart is drawn in $t$ and $u$ at $z = L$, from the boundary to $u_0$; there $\Gamma^z{}_{tt}$ turns the null curves out of the plane, which the caption says.
- Conformal diagrams. On the plane of $t$ and $r$ of the global and the black hole charts the metric is $fL^2(-d\tau^2 + d\mu^2)$ with $d\mu = dr/(L\sqrt f)$, and $\mu$ runs over $|\mu| < \mu_0 = K(k^2)/\kappa_+ = 1.965$ (Bak, Kim, Yi, and Yoon, eq. (2.7)), checked against the quadrature. The global chart is the strip under Minkowski's maps; the black hole lives for $|\tau| < \pi/2$, so its diagram is the rectangle $2\mu_0 \times \pi$, wider than it is tall, as Bak, Gutperle, and Karch (0708.3691) found. $\mu$ is a cubic spline of the quadrature out to $12L$ and the exponential tail beyond.
- Embedding diagram: the slice $t = 0$ of the black hole changing in time, each circle of $\theta$ of radius $r_0\sqrt f$, narrowest at $r = 0$, drawn out to $|r| = 1.177L$, where the radius grows as fast as $|r|$. Its moment is drawn on the black hole's spacetime diagram and conformal diagram; the other charts are other spacetimes, and `slices.HIDDEN` says so for each of their views.
- Curvature figure, by `curvature.py` from the stored scalars: across the slices of the black hole changing in time, where $K$ dips to $10.67/L^4$ and $R$ rises to $-5.38/L^2$ in the middle and both tend to anti-de Sitter's $12/L^4$ and $-6/L^2$; and across one half of the solution of five dimensions, from anti-de Sitter's $40/L^4$ and $-20/L^2$ at $u = 0$ to $36.6/L^4$ and $-18.3/L^2$ at $u_0$.

Nothing is left out under `NOT_DRAWN`.
