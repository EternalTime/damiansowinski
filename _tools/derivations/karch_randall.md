# The Karch-Randall wall: derivation notes

The page holds five charts of a wall of zero thickness with three dimensions of space in anti-de Sitter space of five dimensions and radius $L$, from Andreas Karch and Lisa Randall, JHEP 05 (2001) 008, hep-th/0011156 (KR), and their JHEP 06 (2001) 063, hep-th/0105132 (KR2), each read from its arXiv text.
Every chart is in the signature $(-,+,+,+,+)$ with factors of $c$ explicit; KR write $(+,-,-,-,-)$ and a dimensionless time.
Off the wall each chart solves $R_{\mu\nu} = -(4/L^2)g_{\mu\nu}$, and a wall of tension $\sigma$ at $r = 0$, with $r$ the proper distance across it, puts $-(8\pi G_5/c^4)\sigma g_{\mu\nu}\delta(r)$ into $G_{\mu\nu}$ along it and nothing into $G_{rr}$.
KR's eq. (3) gives the warp factor below the critical tension, $\cosh((r_0 - |r|)/L)/\cosh(r_0/L)$ with $A(0) = 0$, and the jump of its slope gives $(8\pi G_5/c^4)\sigma = (6/L)\tanh(r_0/L)$, their $\lambda = (3/L)\tanh(c/L)$ with $c$ written $r_0$; above it the warp factor is $\sinh((r_0 - |r|)/L)/\sinh(r_0/L)$ and $(8\pi G_5/c^4)\sigma = (6/L)\coth(r_0/L)$.
The wall's radius is $\ell = L\cosh(r_0/L)$, from KR's eq. (5), $\Lambda_{AdS} = -1/(L^2\cosh^2(c/L))$, and KR2's eq. (9), $\ell^2 = L^2(1 + C^2)$ with $C = \sinh(r_0/L)$.
`karch_randall.py` beside this file holds the charts and their checks, and `karch_randall_drawings.py` the drawings.

## The charts and their sources

- `global`, "Global Anti-de Sitter Slices": KR eqs. (30) and (31) with $|r|$ in place of $r$, their dimensionless time written $ct/\ell$, so that $t$ is the proper time of an observer at rest on the wall at $\rho = 0$: $ds^2 = (a^2/\cos^2\rho)(-c^2dt^2 + \ell^2(d\rho^2 + \sin^2\rho\,d\Omega^2)) + dr^2$, $a = \cosh((r_0 - |r|)/L)/\cosh(r_0/L)$.
- `horospheric`, "Horospheric Anti-de Sitter Slices": Oliver DeWolfe, Daniel Z. Freedman, Steven S. Gubser, and Andreas Karch, Phys. Rev. D 62, 046008 (2000), hep-th/9909134, eqs. (16), (17) and (30), the same warp factor over the slices written $e^{2x_3/\ell}(-c^2dt^2 + dx_1^2 + dx_2^2) + dx_3^2$.
  As $r_0$ grows without bound, $a \to e^{-|r|/L}$ and $e^{2x_3/\ell} \to 1$, which is Randall and Sundrum's proper distance chart with $k = 1/L$.
- `de_sitter`, "De Sitter Slices": KR eq. (3) above the critical tension, the warp factor $a = \sinh((r_0 - |r|)/L)/\sinh(r_0/L)$ over de Sitter slices of radius $L\sinh(r_0/L)$, written in the flat slicing of Nemanja Kaloper, Phys. Rev. D 60, 123506 (1999), hep-th/9905210, with $H = c/(L\sinh(r_0/L))$ and $b = e^{Ht}$; horizons at $|r| = r_0$.
- `poincare_one_side`, "Poincaré, One Side": KR2 eqs. (5), (8) and (9), anti-de Sitter space in the Poincaré chart, $(L^2/z^2)(-c^2dt^2 + dx_1^2 + dx_2^2 + dw^2 + dz^2)$, their $x$ written $w$, with the wall at $w = Cz$, $C = \sinh(r_0/L)$, and the side kept $w \le z\sinh(r_0/L)$, which holds the half $w < 0$ of the boundary $z = 0$.
- `global_one_side`, "Global, One Side": KR eqs. (32) and (33), anti-de Sitter space in global coordinates with their $\tilde{r}$ and $\tilde{\rho}$ written $\chi$ and $\psi$ and their time written $ct/\ell$.
  Eq. (32) at $r = 0$ gives $\sinh^2\chi\cos^2\psi = \sinh^2(r_0/L)$, so the wall is $\sinh\chi\cos\psi = \sinh(r_0/L)$ and the side kept is $\sinh\chi\cos\psi \le \sinh(r_0/L)$, which holds the half $\psi > \pi/2$ of the boundary.

Not charted: KR2 eqs. (46) and (47), a wall between anti-de Sitter spaces of two radii $L_L$ and $L_R$.
It is another member than the wall of one radius the History describes, and the page holds one letter $L$ for the radius.

## How the charts are printed

The charts that cross the wall hold $a$ and $T = \tanh((r_0 - |r|)/L)$, or $C = \coth((r_0 - |r|)/L)$ above the critical tension, as names of $r$ with $\partial_ra = -\mathrm{sgn}(r)Ta/L$ and $\partial_rT = -\mathrm{sgn}(r)(1 - T^2)/L$.
The two names are bound, $a^2(1 - T^2) = L^2/\ell^2$ and $a^2(C^2 - 1) = L^2H^2/c^2$, so each value is printed with every power of $T$ or $C$ above the first written by that relation, with $\ell$ and $H$ held as symbols while printing.
The curvature then prints as anti-de Sitter space's, $R = -20/L^2 + (16/L)T\delta(r)$ and $K = 40/L^4$ off the wall, and the Weyl tensor vanishes, since a warped product of a line with a space of constant curvature is conformally flat.
`verify_metrics.py` holds the names without their slopes and writes them out in full wherever two values are compared, where the relation holds by itself; it passed all five charts.
The de Sitter chart's scale factor is held as $b = e^{Ht}$, written $e^{Ht/c}$ in the chart $x^0 = ct$, as the moving chart of the self tuning walls is.

## The checks

Each chart is checked at events in thirty digits, at $(L, r_0) = (13/10, 9/10)$ and $(1/2, 7/5)$ with $c = 3/2$: $R_{\mu\nu} + (4/L^2)g_{\mu\nu} = 0$ at $r = \frac{2}{5}r_0$ and $-\frac{7}{10}r_0$, and for the three charts crossing the wall the delta in $G_{\mu\mu}$ against $-(6/L)\tanh(r_0/L)g_{\mu\mu}$ along it, or $\coth$ above the critical tension, and none in $G_{rr}$.
The horospheric warp factor is held to Randall and Sundrum's $e^{-|r|/L}$ at $r_0 = 40L$.
The one-sided Poincaré chart pulled back along $z = \ell e^{-x_3/\ell}/\cosh((r_0 - r)/L)$, $w = \ell e^{-x_3/\ell}\tanh((r_0 - r)/L)$ is the horospheric chart's side $r > 0$, which puts the wall $r = 0$ at $w = z\sinh(r_0/L)$; the one-sided global chart pulled back along KR's eq. (32) is the global chart's side $0 < r < r_0$.

## The drawings

Every drawing is in units of $L$ at $r_0 = L$, so $\ell = L\cosh 1 = 1.543L$.
On the plane of $t$ and $r$ the metric is $-a^2c^2dt^2 + dr^2$, and the rays keep $ct \mp Z(r)$ with $Z = \mathrm{sgn}(r)\,\ell(\mathrm{gd}(r_0/L) - \mathrm{gd}((r_0 - |r|)/L))$, $\mathrm{gd}(x) = \arctan\sinh x$, which is finite at the boundary, $\ell(\mathrm{gd}(r_0/L) + \pi/2) = 3.76L$; above the critical tension $Z = \mathrm{sgn}(r)L\sinh(r_0/L)\ln(\tanh(r_0/2L)/\tanh((r_0 - |r|)/2L))$, which grows without bound at the horizons.
The global and horospheric charts give the same plane, through $\rho = 0$ and $x_1 = x_2 = x_3 = 0$; the one-sided Poincaré chart is drawn on its plane $z = L$, flat, out to the wall at $w = L\sinh 1$, and the one-sided global chart along $\psi = 0$ from the centre to the wall at $\chi = 1$, where the rays keep $ct \mp \ell\,\mathrm{gd}(\chi)$.
The conformal diagram is the global plane by Minkowski's maps $p, q = \arctan(T \mp X)$ of $(ct, Z)$: the strip $|Z| < 3.76L$, its edges the boundary, which each side of the wall keeps, and its axis the wall.
The embedding diagram is the horospheric slice $t = 0$, $x_1 = x_2 = 0$, with $x_3$ rolled up with period $2\pi L$, so that each circle has radius $La$: it narrows from the wall to radius $L/\cosh 1$ at $|r| = r_0$ and widens beyond, and stops at $|r| = r_0 + L\,\mathrm{arcsinh}(\cosh(r_0/L)) = 2.22L$, where the radius changes as fast as $r$.
The curvature figure draws $K$ across the wall from the stored scalars of the horospheric and de Sitter charts, $40/L^4$ on each side; the Ricci scalar holds the delta on the wall, which no sampled curve draws, so it has no panel.
The moment $t = 0$ of the embedding is marked on the global and horospheric planes out to the embedding's reach, on the one-sided Poincaré plane from the box's left edge to the wall, along $w = L\sinh((r_0 - r)/L)$, and on the one-sided global line across the whole box.
The de Sitter chart's plane is another member than the one embedded, so the moment $t = 0$ is not drawn on it, and `exceptions/karch_randall.json` says so.
