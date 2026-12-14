# The self tuning walls: derivation notes

The page holds five charts of a flat wall in five dimensions with a massless scalar in the bulk, from Nima Arkani-Hamed, Savas Dimopoulos, Nemanja Kaloper, and Raman Sundrum, Phys. Lett. B 480, 193 (2000), hep-th/0001197 (ADKS), and Shamit Kachru, Michael Schulz, and Eva Silverstein, Phys. Rev. D 62, 045021 (2000), hep-th/0001206 (KSS), each read from its arXiv text.
Every chart is in the signature $(-,+,+,+,+)$, in units with $\kappa = 8\pi G_5/c^4 = 2$ as on the thick walls, with a canonical scalar, $T_{ab} = \partial_a\phi\,\partial_b\phi - g_{ab}(\frac{1}{2}(\partial\phi)^2 + V)$, so that off the wall $R_{ab} = 2\partial_a\phi\,\partial_b\phi + \frac{4}{3}Vg_{ab}$ and $\Box\phi = dV/d\phi$.
A wall of tension $\sigma(\phi)$ at $n = 0$, with $n$ the coordinate across it, puts $-2\sigma g_{\mu\nu}\delta(n)/\sqrt{g_{nn}}$ into $G_{\mu\nu}$ along it and $\sigma'(\phi)\delta(n)/\sqrt{g_{nn}}$ into $\Box\phi$, the Israel conditions $[A'] = -\kappa\sigma/3$ and $[\phi'] = d\sigma/d\phi$ for $ds^2 = e^{2A}\eta + dy^2$.
KSS's scalar has the kinetic term $\frac{4}{3}(\partial\phi)^2$ in units with $\kappa^2 = 1/2$, so the canonical scalar here is $\sqrt{2/3}$ times theirs, their band $-4/3 < f'/f < 4/3$ is $|d\ln\sigma/d\phi| < \sqrt{8/3}$, and ADKS's coupling $e^{2\kappa_5\phi}$ is $e^{\sqrt{8/3}\,\phi}$.
`self_tuning_walls.py` beside this file holds the charts and their checks, and `self_tuning_walls_drawings.py` the drawings.

## The charts and their sources

- `proper`, "Arkani-Hamed, Dimopoulos, Kaloper, and Sundrum, Proper Distance": ADKS eq. (13) and KSS (2.37)-(2.39), $ds^2 = f^{1/2}(-c^2dt^2 + d\mathbf{x}^2) + dy^2$, $f = 1 - |y|/\ell$, $\phi = \phi_0 - \frac{\sqrt{6}}{4}\ln f$, $\sigma = \frac{3}{4\ell}e^{\sqrt{8/3}(\phi - \phi_0)}$, so $\ell = 3/(2\kappa\sigma)$ on the wall.
- `conformal`, "Binétruy, Cline, and Grojean, Conformally Flat": Pierre Binétruy, James M. Cline, and Christophe Grojean, hep-th/0007029 (BCG), eqs. (6)-(8) and (10), $\Omega(z) = (1 - |z|/z_c)^{1/3}$ and $y_c = \frac{3}{4}z_c$; their $z_c$ is written $z_s$ and $\phi = \phi_0 - \sqrt{2/3}\ln u$, $u = 1 - |z|/z_s$, $\sigma = e^{\sqrt{8/3}(\phi - \phi_0)}/z_s$.
- `two_sided`, "Kachru, Schulz, and Silverstein, Two Distances": KSS (2.18)-(2.26), the warp factor $(1 - y/\ell_1)^{1/2}$ for $y > 0$ and $(1 + y/\ell_2)^{1/2}$ for $y < 0$, $\phi = \phi_0 - \frac{\sqrt{6}}{4}\mathrm{sgn}(y)\ln f$, so that $1/\ell_{1,2} = \sigma(4 \pm \sqrt{6}\beta)/3$ with $\beta = d\ln\sigma/d\phi$ on the wall, $\sigma = \frac{3}{8}(1/\ell_1 + 1/\ell_2)$ and $\beta = \frac{2\sqrt{6}}{3}(\ell_2 - \ell_1)/(\ell_2 + \ell_1)$.
  The checker reads no sign as the subscript of a command, so KSS's two distances are written $\ell_1$ on the side $y > 0$ and $\ell_2$ on the side $y < 0$.
  Every value off the wall is printed in $k$, which is $1/\ell_1$ on one side and $1/\ell_2$ on the other.
- `moving`, "Binétruy, Cline, and Grojean, Moving Singularities": BCG (22)-(23), $ds^2 = u^{2/3}(-c^2dt^2 + d\mathbf{x}^2 + dz^2)$, $u = 1 - |z|/z_s - \gamma t$, with their conformal time $\tau$ written $t$ and their $h$ written $\gamma$; the wall's tension is $e^{\sqrt{8/3}(\phi - \phi_0)}/z_s$ at every time, which holds because $u$ is linear in $t$ and $|z|$, BCG's remark after (24).
- `negative_cosmological_constant`, "Kanti, Olive, and Pospelov, Negative Cosmological Constant": Panagiota Kanti, Keith A. Olive, and Maxim Pospelov, hep-ph/0002229 (KOP), eqs. (3.22), (3.28) and (3.29), $a^4 = \sinh(\omega|y - y_0|)/\sinh(\omega y_0)$ with $\omega^2 = \frac{8\hat\kappa^2}{3}|\Lambda_B|$; with $\hat\kappa^2 = 2$ and their $\Lambda_B$ the constant potential, $V = -3\omega^2/16$, and their $y_0$ is $\ell$.
  The scalar is $\phi = \phi_0 - \frac{\sqrt{6}}{4}\ln(\tanh(\omega(\ell - |y|)/2)/\tanh(\omega\ell/2))$, and on the wall $\sigma = \frac{3\omega}{4}\coth(\omega\ell)$ and $d\ln\sigma/d\phi = \sqrt{8/3}/\cosh(\omega\ell)$, so the symmetric wall with a negative cosmological constant takes a coupling weaker than ADKS's; as $\omega\ell$ grows, $e^{2A} \to e^{-\omega|y|/2}$, Randall and Sundrum's warp factor with $k = \omega/4$.

Each chart holds its function of the distance, $f$, $u$, or $F$ and $C = \coth(\omega(\ell - |y|))$, as a name with its first derivatives declared, `HELD` and `RATES`, so that no root of a sum in $|y|$ is ever formed.
The checker splits such a root with its leading term positive, $|y| - \ell$ for $\ell - |y|$, and takes the coefficient of a delta on the wall on the other branch of that root, which turns the sign of the wall's delta; with the names held, the delta comes from $\partial_y\,\mathrm{sgn}(y) = 2\delta(y)$ alone, and its coefficient is printed in the name, which is 1 on the wall.
Every Kretschmann scalar is stated for $y \neq 0$ or $z \neq 0$; the two distances' scalar, read through $\mathrm{sgn}(y)$ squared against the delta, is a Piecewise in sympy, and `verify_metrics.off_support` takes it on its branch away from the wall.

## The checks

Each chart is checked at points in thirty digits, apart from the printed tensors, in `self_tuning_walls.chart_check`, at two sets of constants, one with $\gamma < 0$:

- the bulk equations on both sides of the wall, from the metric with its names written out;
- on the wall, the delta in $G_{\mu\nu}$ against $-2\sigma g_{\mu\nu}/\sqrt{g_{nn}}$ and nothing in $G_{nn}$, and the jump of $\sqrt{-g}g^{nn}\partial_n\phi$ against $\sigma'$, with $\sigma$ and $\sigma'$ as each convention states them;
- the conformal chart pulled back along $y = \ell(1 - u^{4/3})$ onto the proper chart at $\ell = 3z_s/4$, the two distances at $\ell_1 = \ell_2$ against the proper chart, the moving chart at $\gamma = 0$ against the conformal chart, and the negative cosmological constant at $\omega\ell = 10^{-12}$ against the proper chart;
- the proper chart with $\sqrt{6}/3$ in place of $\sqrt{6}/4$ in its scalar fails the bulk, so the check can fail.

`verify_metrics.py --metric self_tuning_walls` checks every printed value of the five charts against sympy and the dimensions of every term; it took 7.5 seconds on 14 December 2026, and each chart printed in under 3 seconds.
`_tools/test_self_tuning_walls.py` holds each line element at points to its source equation, the wall's delta to a positive tension, the History's bound to KSS's 4/3, and the drawings to the members they draw.

## The drawings

The symmetric wall is drawn at $\ell = 1$, its conformally flat chart at $z_s = 4/3$, the two distances at $\ell_1 = 1$ and $\ell_2 = 2$, the moving singularities at $z_s = 4/3$ and $\gamma = 3c/8$, so that they close on the wall at $c/2$ and meet it at $ct = 8/3$, and the negative cosmological constant at $\ell = 1$ and $\omega = 2$.

- Spacetime diagrams: the plane of $t$ and the coordinate across the wall for each chart, $x_1 = x_2 = x_3 = 0$, no Christoffel symbol turning a ray out of it.
  The rays keep $ct \mp Z(y)$, $Z = \int_0^y f^{-1/4}dy = \mathrm{sgn}(y)\frac{4\ell}{3}(1 - f^{3/4})$, which is $z$, on the proper chart, $(4\ell_1/3)(1 - f^{3/4})$ and $-(4\ell_2/3)(1 - f^{3/4})$ on the two sides, $ct \mp z$ on the two conformally flat charts, and $ct \mp Z$ with $Z = \int_0^y F^{-1/4}dy$, a quadrature, on the negative cosmological constant; `null_rays.py --verify` measured a drift of at most $5.2 \times 10^{-7}$.
- Conformal diagrams: Minkowski's maps $p, q = \arctan(T \mp X)$ of a pair in which each plane is conformally flat.
  The symmetric wall and its conformally flat chart fill the strip $|Z| < 4\ell/3$ from $i^-$ to $i^+$, the two distances the strip $-8\ell/3 < Z < 4\ell/3$, and the negative cosmological constant the strip $|Z| < Z(\ell) = 1.48\ell$; each edge is a timelike naked singularity, at a finite conformal distance.
  The moving singularities are the lines $|z| = z_s(1 - \gamma t)$, timelike at $c/2$, so their plane runs from $i^-$ to the event where they meet on the wall.
- Embedding diagram: the surface of $y$ and $x_1$ at $t = 0$, $x_2 = x_3 = 0$, of the symmetric wall, $x_1$ rolled up with period $2\pi\ell$ so each circle has radius $\ell f^{1/4}$; $|d\rho/dl| = f^{-3/4}/4$ passes 1 at $f = 4^{-4/3}$, so the surface lies in flat space out to $|y| = (1 - 4^{-4/3})\ell = 0.843\ell$ and stops there on each side.
  The two distances, the moving singularities and the negative cosmological constant are other spacetimes than the one embedded, and their drawings show no moment of it, which `exceptions/self_tuning_walls.json` records.
- Curvature figure: $K$ across the wall from the stored scalars of the proper chart, $K = 21/(32\ell^4f^4)$, and of the negative cosmological constant at $\omega = 2/\ell$, $K = \omega^4(21C^4 - 48C^2 + 32)/32$, a plain box of one logarithmic panel over $|y| \le 0.95\ell$.
  Every chart's Ricci scalar holds the delta of the wall, which no sampled curve can draw, so the figure has no panel for it.

Every view's text is within the soft 400 characters of the shared count in `view_text.py`, the longest 340.
