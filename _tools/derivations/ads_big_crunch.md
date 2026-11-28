# The big crunch in anti-de Sitter space

The collapse Hertog and Horowitz found in supergravity, J. High Energy Phys. 07 (2004) 073, hep-th/0406134, and 04 (2005) 005, hep-th/0503071, has numerical solutions only.
The charts are of the solution in closed form of another truncation of the same supergravity, with one scalar field $\Phi$ and the potential $V = -\frac{3}{\kappa^2L^2}\cosh(\sqrt{2/3}\,\kappa\Phi)$, $\kappa^2 = 8\pi G/c^4$.
They are written and checked by `ads_big_crunch.py`, and the drawings by `ads_big_crunch_drawings.py`, both beside this file.

## The solution

Write $h = \tanh(\kappa\Phi/\sqrt6)$.
The metric is $1 - h^2$ times that of anti-de Sitter space of radius $L$, with $1/h = \cosh z_0 + X_0\sinh z_0$ and $X_0$ the first coordinate of the unit hyperboloid $-X_0^2 - X_4^2 + X_1^2 + X_2^2 + X_3^2 = -1$.
Its one parameter is $z_0 > 0$, with $g_0 = e^{-z_0}$; $z_0 \to \infty$ is anti-de Sitter space.
The surfaces $X_0 > 1$ are de Sitter spaces outside the light cone of the event $X_0 = 1$, $X_4 = 0$, and the surfaces $|X_0| < 1$ hyperbolic spaces inside it.
The crunch $h = 1$ is $X_0 = -\tanh(z_0/2)$: it meets the boundary at $ct = \pi L/2$ and the centre at $ct = L\arccos(-\tanh(z_0/2))$.

With $u = h^2(1 - 2h\cosh z_0 + h^2)/(1 - h^2)^3$ the square of the gradient of $\mathrm{artanh}\,h$ in units of $1/L$ and $v = (1 + h^2)/(1 - h^2)$, the Weyl tensor vanishes, $L^2R = 6u - 12v$, and $L^4K = 12\left((2u - v)^2 + (u + v)^2\right)$.

## The charts and their sources

- `global`, coordinates $(t, \psi, \theta, \phi)$, is Kumar and Vaganov's (4.23), J. High Energy Phys. 02 (2016) 026, arXiv:1510.03281, with their $\tau = ct/L$ and $4g_0^2/\left((1 + g_0^2)\cos\psi + (1 - g_0^2)\cos\tau\right)^2 = 1/(\cosh z_0\cos\psi + \sinh z_0\cos\tau)^2$.
- `outside`, coordinates $(\tau, z, \theta, \phi)$, is their (4.1) to (4.3) of J. High Energy Phys. 02 (2016) 065, arXiv:1512.07184, with their time of the de Sitter slices written $\tau$.
  The conformal factor $1/\sinh^2z - 1/\sinh^2(z + z_0)$ is $A^2 - B^2$ with $A = \coth z$ and $B = \coth(z + z_0)$.
- `open`, coordinates $(\eta, \chi, \theta, \phi)$, is the first paper's (2.13) with the factor of (4.9), where $v = \sin\eta$; $\hat\sigma$ is written $\eta$.
- `open_conformal`, coordinates $(w, \chi, \theta, \phi)$, is the second paper's (4.4) to (4.6), with $A = \tanh w$ and $B = \tanh(w + z_0)$; $\tan(\eta/2) = e^{-w}$, so the future is toward smaller $w$.
- `null`, coordinates $(U, V, \theta, \phi)$, is the first paper's (4.20) and (4.21), with the 2-sphere of (4.8).
- `half_space`, coordinates $(t, x, y, \zeta)$, is de Haro, Papadimitriou, and Petkou's (2) and (11), Phys. Rev. Lett. 98, 231601 (2007), hep-th/0611315, continued to real time; $a = b\cosh z_0$.
- `instanton`, coordinates $(z, \psi, \theta, \phi)$, is the first paper's (4.3) in the second's $z$, $u = \sinh z$; it is Riemannian.

The first paper's (4.8) and (4.9) in $u$ and $v$ are the charts `outside` and `open` with their radius and time renamed, $u = \sinh z$ and $v = \sin\eta$, and have no chart of their own.
Hertog and Horowitz's numerical solutions have no chart.

Units: $t$ is a time, $L$, $x$, $y$, $\zeta$, $a$, and $b$ lengths, and the rest pure numbers.

## How the charts print

Three charts hold $A$ and $B$, whose slopes are $1 - A^2$ and $1 - B^2$, so every value is a rational function of the two.
The other four print with $h$ held and no slope declared: the curvature keeps its form only through the relation of $h$ with the coordinates, so the tensors are built with $h$ and its derivatives standing, and the checker writes them out where it compares.
`Forms` in `ads_big_crunch.py` writes each value in $h$ and a few generators with no relation left among them, so that one that vanishes is exactly zero, and prints the shortest of a few spellings.
On 2026-11-28 the seven printed in 1 to 24 seconds each but for `open`, 199 to 216 seconds.
Comparing the Kretschmann scalar of `half_space` with the one computed takes about two minutes, past the checker's 120 seconds, and `BUDGETS` raises it for that chart.
The checker and `metric_tags.py` read the `global` chart with $h$ written out; its tag facts took 214 seconds, with `--chart-seconds 560`.

## The checks

`chart_check` holds every chart at points, in forty digits, at $z_0 = 3/10$, $1$, and $9/4$ with $L = 13/10$, off the axes, on both sides of the light cone and beside the crunch where the chart has them.

- Einstein's equations $R_{\mu\nu} = \kappa^2\partial_\mu\Phi\,\partial_\nu\Phi + \kappa^2Vg_{\mu\nu}$ and the wave equation $\Box\Phi = V'(\Phi)$.
- A control with Hertog and Horowitz's potential $-2 - \cosh\sqrt2\phi$, which has to fail.
- The metric as $L^2(1 - h^2)$ times the one the hyperboloid induces, with $1/h = \cosh z_0 + X_0\sinh z_0$, for the instanton on the hyperbolic 4-space, so that the seven charts are one solution.
- Wrong line elements run once by hand on 2026-11-28, each refused in Einstein's equations: $1 - 2h^2$ for $1 - h^2$ in the global chart, $A^2 - 2B^2$ outside the light cone, $2\sin^2\eta$ in the open universe, $2B^2 - A^2$ in its conformal time, $-5\,dU\,dV$ in the null chart, $1 - h^4$ in the half space, and $2\,dz^2$ in the instanton.

## The drawings

Every drawing takes $z_0 = 1$: the crunch meets the boundary at $ct = \pi L/2$, the centre at $ct = 2.05\,L$, and the light cone bounds the open universe, $\eta$ from $0$ to $2.05$.

- The plane of $t$ and $\psi$ is drawn through the centre, from below the big bang to above the crunch; light runs at 45°.
  The planes of $\tau$ and $z$, of $\eta$ and $\chi$, and of $w$ and $\chi$ are drawn on their charts' ranges, the last with $-w$ upward, so that the future is up.
  The plane of $U$ and $V$ is drawn on the half $V \ge U$, and the plane of $t$ and $\zeta$ at $x = y = 0$, with $b$ the unit of length.
  The region beyond the crunch, the big bang, and the boundary is hatched, and the crunch and the big bang are checked to be curvature singularities.
- The instanton is positive definite, with no null direction, and has no spacetime diagram.
- The conformal diagram is the strip $T = ct/L$, $X = \psi$ itself, in which light runs at 45°, with one view of the whole spacetime and one for each of the charts outside and inside the light cone.
- The embedding diagram draws two views, both in three dimensional Minkowski space, where the circles of each grow faster than the distance out to them.
  The moment $t = 0$ is drawn out to $\psi = 1.2$: $d\rho/ds = (A^2 + AB + B^2 - 1)/(A + B)$, which is 1 at the centre and above 1 out of it.
  The moments of the open universe are hyperbolic planes of radius $a = L\sqrt{1 - h^2}\sin\eta$, a movie from $\eta = 0.2$ to $2$ with a frame every $0.05$; $a$ is greatest, $0.81\,L$, at $\eta = 1.32$.
  The instanton's surface of $z$ and $\phi$ is the surface of the moment $t = 0$, since that moment is its equator.
- The curvature figure draws the stored $K$ and $R$ of the open universe against $\eta$ and of the region outside the light cone against $z$.
  On the light cone $K = 24\coth^2z_0/L^4 = 41.4/L^4$ and $R = -12\coth z_0/L^2 = -15.8/L^2$; toward the boundary they are anti-de Sitter space's $24/L^4$ and $-12/L^2$.
  At a proper time $s$ before the crunch $Ks^4 \to 20/27$ and $Rs^2 \to -2/3$, as where the scale factor falls as $s^{1/3}$.
- The moment $t = 0$ is drawn on the global chart, on $\tau = 0$, on $U = -V$, and on $t = 0$ of the half space, and the moments of the open universe on every plane that crosses the inside of the light cone.
