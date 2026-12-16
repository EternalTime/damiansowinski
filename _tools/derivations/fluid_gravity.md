# Fluid/Gravity Correspondence

The black brane of anti-de Sitter space of five dimensions in the coordinates of Sayantani Bhattacharyya, Veronika E. Hubeny, Shiraz Minwalla, and Mukund Rangamani, JHEP 02 (2008) 045, arXiv:0712.2456, read in full: the brane moving at a constant velocity, their (2.2) to (2.5), and their metric to first order in the gradients, (4.20) to (4.24).
The charts are written and checked by `fluid_gravity.py`, the drawings by `fluid_gravity_drawings.py`, and the page's own tests are `_tools/test_fluid_gravity.py`.

## Step 1. Units and letters

Bhattacharyya and coauthors set the radius of anti-de Sitter space to one.
The page restores it as an overall $L^2$, so every coordinate and every parameter but $L$ is a pure number in units of $L$, the ingoing time $v$ in units of $L/c$, and $v$ is itself the chart's $x^0$.
Einstein's equations are $R_{MN} = -(4/L^2)g_{MN}$, their $E_{MN} = R_{MN} - g_{MN}R/2 - 6g_{MN} = 0$ at $L = 1$, with $\Lambda = -6/L^2$.
The letters are theirs and hold one meaning on both charts: $b$ fixes the temperature $T = 1/(\pi b)$ and puts the horizon at $r = 1/b$, $r$ is the radial coordinate with the singularity at $r = 0$, and $u^\mu$ is the velocity of the fluid.

## Step 2. The moving brane

Their (2.2) is $ds^2 = -2u_\mu dx^\mu dr - r^2f(br)u_\mu u_\nu dx^\mu dx^\nu + r^2P_{\mu\nu}dx^\mu dx^\nu$ with $f(r) = 1 - 1/r^4$ and $P_{\mu\nu} = \eta_{\mu\nu} + u_\mu u_\nu$.
The page moves the brane along $x$ with the rapidity $\zeta$, $u^\mu = (\cosh\zeta, \sinh\zeta, 0, 0)$, their $u^v = 1/\sqrt{1 - \beta^2}$ and $u^x = \beta/\sqrt{1 - \beta^2}$ at $\beta = \tanh\zeta$.
The rapidity keeps every component a polynomial in $\cosh\zeta$ and $\sinh\zeta$: the checker's canonical form wrote $\sqrt{1 - \beta^2}$ as $i\sqrt{\beta - 1}\sqrt{\beta + 1}$ and evaluated it on the wrong branch, and `chart_printer.hyperbolic` writes the printed components back in $\cosh\zeta$ and $\sinh\zeta$.
`_moving_brane` holds the published chart at four points of rational parameters and coordinates, in forty digits and with no symbolic simplification, to:

- $R_{MN} + (4/L^2)g_{MN} = 0$ in every component, and the same for (2.2) written out by hand; the control is the brane with $f = 1 - 1/(br)^3$, which fails;
- every component equal to (2.2);
- $g^{rr} = r^2f(br)/L^2$, zero at $r = 1/b$; the control $r = 1/b + 1/7$ fails;
- $k = u^\mu\partial_\mu$ a geodesic generator of the horizon with $k^\nu\nabla_\nu k^\mu = \kappa k^\mu$ and $T = \kappa/2\pi = 1/(\pi b)$ in units of $\hbar c/(k_BL)$; the control $1/(2\pi b)$ fails;
- $K = 8(5 + 9/(b^8r^8))/L^4$, which diverges at $r = 0$;
- at $T = 0$, $1/b = 0$, the Riemann tensor of anti-de Sitter space of five dimensions, $R_{abcd} = -(g_{ac}g_{bd} - g_{ad}g_{bc})/L^2$; the control is the brane at $b = 2$;
- `_boost`: the brane at rest, (2.5), $L^2(2\,dV\,dr - r^2f(br)\,dV^2 + r^2(dX^2 + dy^2 + dz^2))$, pulled back through the boost $V = v\cosh\zeta - x\sinh\zeta$, $X = x\cosh\zeta - v\sinh\zeta$ of the boundary coordinates, is the chart; the boost with $\zeta$ reversed fails;
- `_stu`: the uncharged flat member of the STU black holes as `stu_black_holes.json` publishes it, at $q_i = 0$ and $\mu = L^2/b^4$, through $ct = L(v - r_*)$ with $dr_*/dr = 1/(r^2f(br))$, is the brane at rest; $\mu = 2L^2/b^4$ fails;
- `_stress_zeroth`: the boundary stress tensor of the brane at rest in Fefferman and Graham's coordinates, $r^2 = 1/z^2 + z^2/(4b^4)$, is $\mathrm{diag}(3, 1, 1, 1)/(16\pi Gb^4)$, traceless, and its boost is $(\eta_{\mu\nu} + 4u_\mu u_\nu)p$ with $p = \pi^4T^4/(16\pi G)$ and $s = (e + p)/T = 1/(4Gb^3)$, their (2.8) and (2.9); the map $r^2 = 1/z^2 + z^2/(2b^4)$ and a trace taken with the energy density $p$ fail.

## Step 3. The shear flow

Their (4.24) is the metric to first order in the gradients of $u^\mu$ and $b$.
The page takes the shear flow $u^\mu = (1, ay, 0, 0)$ at constant $b$, which obeys the conservation of the stress tensor, their (4.23), with nothing from the expansion or the acceleration of the flow; the shear is $\sigma_{xy} = a/2$, and (4.24) adds $2r^2bF(br)\sigma_{\mu\nu}dx^\mu dx^\nu$ to the terms of the moving brane expanded to first order in $a$.
$F$ of (4.20) is held as a function of $r$ with its slope declared, `HELD` and `RATES` in `verify_metrics.py`, and `ORDERS` cuts every tensor at first order in $a$, as the convention says.
`_shear_flow` holds the chart at four points to:

- $R_{MN} + (4/L^2)g_{MN} = 0$ at first order in $a$;
- the declared slope of $F$ against the derivative of (4.20); the slope with its sign reversed fails;
- $g^{rr} = 0$ at $r = 1/b$ to first order; $r = 1/b + 1/7$ fails;
- `_whole_residual`: the residual of the whole metric, with $F$ written out, is of second order in $a$, a ratio of 4 when $a$ doubles; without the $F$ term the ratio is 2, a residual of first order, which fails;
- `_constraints`: the expanding flow $b = 1 + \epsilon v$, $\beta_x = 3\epsilon x$, which obeys (4.23), solves the constraint equations at first order at the origin and nearby, through (4.22) with constant gradients; the same $b$ with the fluid at rest breaks (4.23), and its constraint residual is of first order, which fails;
- `_viscosity`: $F$ against its integral from (4.20), $\int_{br}^\infty (x^2 + x + 1)/(x(x + 1)(x^2 + 1))\,dx$, by quadrature, and its expansion far away, $1/(br) - 1/(4b^4r^4)$, whose second term gives the shear viscosity $\eta = 1/(16\pi Gb^3)$; with the entropy density $s = 1/(4Gb^3)$ of the horizon, $\eta/s = 1/(4\pi)$, the value Bhattacharyya and coauthors state with Policastro, Son, and Starinets's; the integral from 1, the coefficient $-1/2$ and $\eta/s = 1/(2\pi)$ fail.

`print_charts.py --metric fluid_gravity --system moving_brane --budget 3600` prints the moving brane in 4 s, and the shear flow in 6 s; `verify_metrics.py --system fluid_gravity/moving_brane` and `--system fluid_gravity/shear_flow` check both.

## Step 4. Tags

Both charts have $R = -20/L^2$ and $K = 8(5 + 9/(b^8r^8))/L^4$.
The moving brane is an exact solution and the shear flow an approximate one, so the page carries both tags, as the third reading asked; the build added Einstein space, from $R_{MN} = -(4/L^2)g_{MN}$, and stationary, from the moving brane, beside time-dependent, which the shear flow's $y$ and the History's flows hold.

## Step 5. The drawings

Every drawing is of the moving brane at rest, $\zeta = 0$, at $b = 1$ and $L = 1$, where the horizon is $r = 1$, $g^{rr} = (r^4 - 1)/r^2$ on the plane of $v$ and $r$, and the tortoise coordinate is $r_* = \int dr/(r^2f) = \tfrac{1}{4}\ln|(r - 1)/(r + 1)| + \tfrac{1}{2}\arctan r$, zero at $r = 0$ and $\pi/4$ on the conformal boundary.
The static time of the brane at rest is $t = v - r_*$, and every drawing marks its moment $v = r_*$.

- Spacetime diagram: the plane of $v$ and $r$ ($x = y = z = 0$) against $v - r$, oriented `ingoing`, whose ingoing rays are $v$ constant and outgoing rays $v - 2r_*$ constant, given as closed forms and checked by `--verify` to $10^{-7}$.
- Embedding diagram: the surface swept through every $r$ by the circle $x^2 + y^2 = 1$ of the plane $z = 0$ at the moment $v = r_*$. Rotation of the plane of $x$ and $y$ about the origin is an isometry of the brane at rest, so the circle closes in the spacetime itself, and the surface has $dl^2 = dr^2/(r^2f) + r^2d\phi^2$ with no periodicity read into a translation. It has a throat at the horizon joining two exteriors, lies level where $r^2f = 1$, $r^4 - r^2 - 1 = 0$, $r = 1.2720$, and goes on in three dimensional Minkowski space to $r = 3$, as the black string of the topological black holes does; 34 checks.
- Conformal diagram: the tower of Schwarzschild-anti-de Sitter with this $f$, `brane_tower`: $1/f$ has the residues $1/4$, $-1/4$, $-i/4$, $i/4$ at $r = 1$, $-1$, $i$, $-i$, the surface gravity is $\kappa = 2$, so $T = 1/\pi$, Kruskal's $UV = (1 - r)/(1 + r)\,e^{2\arctan r}$ is 1 on the singularity and $-e^\pi$ on the conformal boundary, which crosses $T = 0$ at $X = 2\arctan e^{\pi/2} = 2.732$, and the ingoing chart covers the exterior and the black hole; one chart and 18 limits checked.
- Curvature figure: the stored $K$ against $r$ from $0.3$ to $4$ on a logarithmic scale from $10$ to $10^7$, $112/L^4$ at the horizon and $40/L^4$ far out, with the horizon marked; the stored Ricci scalar is the constant $-20/L^2$, checked and not drawn, as Linet and Tian's constant Ricci scalar is not; 13 checks.

The shear flow is not drawn: it holds at small $a$, where its plane of $v$ and $r$ is the moving brane's to the eye, as Lense and Thirring's weak field chart is flat to the eye.
