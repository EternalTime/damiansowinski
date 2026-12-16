# The galaxy of Cooperstock and Tieu

`cooperstock_tieu_galaxy.py` prints the three charts and `cooperstock_tieu_galaxy_drawings.py` draws them; `_tools/test_cooperstock_tieu_galaxy.py` holds the published files.

## Step 1. The class

Every chart is van Stockum's class of stationary axisymmetric dust in comoving coordinates $(t, r, \phi, z)$,
$$ds^2 = -\left(c\,dt - N\,d\phi\right)^2 + r^2d\phi^2 + e^{\nu}\left(dr^2 + dz^2\right),$$
with Balasin and Grumiller's (6)-(10), Vogt and Letelier's (2a)-(2c), and Cooperstock and Tieu's (1)-(12) written in it.
Its Einstein tensor is dust at rest, $G_{ab} = \kappa\rho\,u_au_b$ with $u_a = (-1, 0, N, 0)$ in the chart $x^0 = ct$, exactly when
$$\partial_r^2N - \frac{\partial_rN}{r} + \partial_z^2N = 0,\qquad r\,\partial_z\nu + \partial_rN\,\partial_zN = 0,\qquad 2r\,\partial_r\nu + (\partial_rN)^2 - (\partial_zN)^2 = 0,$$
and then $8\pi G\rho/c^2 = e^{-\nu}\left((\partial_rN)^2 + (\partial_zN)^2\right)/r^2$, which is also the Ricci scalar.
The speed of the dust relative to the observers of zero angular momentum is $cN/r$ exactly: their angular velocity is $-g_{t\phi}/g_{\phi\phi} = -N/(r^2 - N^2)$ and their lapse $r/\sqrt{r^2 - N^2}$.

## Step 2. Cooperstock and Tieu's chart, to first order in $G$

Cooperstock and Tieu, arXiv:astro-ph/0507619 (2005), keep $N$, of order $G^{1/2}$, and $\nu$, of order $G$, and drop $e^{-\nu}$ from the density.
`ORDERS` counts $N$ as first order and $\nu$ as second and keeps second order, which is first order in $G$; the metric components stand uncut, $e^{\nu}$ and $r^2 - N^2$, and every tensor is cut after second order.
At that order the Einstein tensor is dust at rest when $G_{tt} = \left((\partial_rN)^2 + (\partial_zN)^2\right)/r^2$ and every other component vanishes.
$N$ is their Milky Way fit, $N = -r\sum_{n=1}^{10} C_nk_n\,e^{-k_n|z|}J_1(k_nr)$ with $r$, $z$ and $N$ in kpc and the ten pairs $k_n$, $-C_nk_n$ of their Table 1; the factor $r$ is in the appendix of their article of 2007 and missing from the appendix of the preprint, whose $V = 3 \times 10^8 N/r$ m/s and $\rho = 5.64 \times 10^{-14}(N_r^2 + N_z^2)/r^2$ kg/m$^3$ need it.
The $k_n$ are close to $j_{0,n}/35$ kpc$^{-1}$, the zeros of $J_0$ over 35 kpc.
$\nu$ for a sum of modes $N = -\sum a_n r e^{-k_nz}J_1(k_nr)$ above the plane is
$$\nu = -\sum_{m,n}\frac{a_ma_nk_mk_n\,r\,e^{-(k_m + k_n)z}}{2(k_m + k_n)}\left(J_0(k_mr)J_1(k_nr) + J_0(k_nr)J_1(k_mr)\right),$$
which solves both equations for $\nu$ (check at points, residual zero to 30 digits; the control $\nu = 0$ fails); no source prints it, and Vogt and Letelier call it "far from trivial".
`check` holds the printed Einstein tensor, with this $N$ and $\nu$ written in, to dust at three points, and the control $\nu = 0$ fails.

## Step 3. Balasin and Grumiller's chart, exact

Balasin and Grumiller, Int. J. Mod. Phys. D 17, 475 (2008), their (24)-(26): $N = (V_0/2c)\left(2R - 2r_0 + s_1 + s_2 - S_1 - S_2\right)$ with $s_{1,2}$ and $S_{1,2}$ the distances in the flat space of $(r, z)$ to $z = \mp r_0$ and $z = \mp R$ on the axis.
With charges $c_i = (V_0/2c)(1, 1, -1, -1)$ at $z_i = (-r_0, r_0, -R, R)$ and $\rho_i$ those distances,
$$\nu = \nu_0 - \frac{1}{2}\sum_{i,j}c_ic_j\ln\left(\rho_i\rho_j + (z - z_i)(z - z_j) + r^2\right),$$
which is the closed form in the parameter's description; the terms in $\ln r^2$ cancel on the axis because $c_1 + c_3 = c_2 + c_4 = 0$.
On the axis between $\pm r_0$, $\nu = \nu_0 - (V_0^2/2c^2)\ln\left(4Rr_0/(R + r_0)^2\right)$, so $\nu_0 = (V_0^2/2c^2)\ln\left(4Rr_0/(R + r_0)^2\right)$ makes that axis regular, and $\nu \to \nu_0$ far away.
On the plane $z = 0$ this is Fontana, Scali and Cacciatori's (2.10) with $\mu_0 = 0$ (arXiv:2412.13048), which the page's test holds at points.
The four distances are held with their rates and `SQUARED`; $\nu$ is a declared function, since holding it by its rates made the reader differentiate the logarithm symbolically for minutes, and `check` writes its closed form in at points.
The chart's tensors are therefore printed in $N$ and $\nu$, as the single mode's are; the two charts differ in what $N$ and $\nu$ are.
The singular rods $r = 0$, $r_0 < |z| < R$ are Costa, Natário, Frutos-Alfaro and Soffel's.

## Step 4. de Araujo and Wang's single mode, exact

de Araujo and Wang, Gen. Relativ. Gravit. 32, 1971 (2000): $N = \alpha r e^{-|z|}J_1(r)$ with $\nu = -(\alpha^2r/2)e^{-2|z|}J_0(r)J_1(r)$, here with the wave number $k$ kept, $N = \alpha r e^{-k|z|}J_1(kr)$, $\nu = -\tfrac{1}{2}\alpha^2kr\,e^{-2k|z|}J_0(kr)J_1(kr)$.
`check` holds the exact Einstein tensor to dust at two points, and $\nu = 0$ fails.

## Step 5. The plane $z = 0$

$N$ is even in $z$, so $\partial_zN$ jumps by $[\partial_zN] = 2\partial_zN(0^+)$ across the plane in the first and third charts.
The layer's energy density seen by the dust is $8\pi G\mu/c^2 = e^{-\nu/2}\,\partial_rN\,[\partial_zN]/(2r)$ per unit proper area, with an azimuthal stress of minus that and a flow of heat around the axis (Vogt and Letelier).
For the Milky Way fit $\partial_rN > 0$ and $[\partial_zN] < 0$ at 2, 8 and 15 kpc, so $\mu < 0$.
At 8 kpc on the plane the fit gives a density near Fuchs and Phleps's 0.015 solar masses per cubic parsec and a column near their 179 solar masses per square parsec; the test holds both.
Balasin and Grumiller's density on the plane, with $N_z = 0$ there, is $\propto (V + rV')^2/r^2$ against their Newtonian $\propto (V^2 + 2rVV')/r^2$; with the two set equal in the linear regime, the ratio is $3/4$ in the flat regime, their (29)-(31), held by the test with $r_0 = 1$, $R = 10^5$ at $r = 300$.

## Step 6. The drawings

Each chart is drawn on its plane $z = 0$, fixed by $z \to -z$, in $t$ and $r$ with the circles of $\phi$ divided out (`quotient="phi"`), along the light rays of no angular momentum, $c\,dt/dr = \pm e^{\nu/2}\sqrt{r^2 - N^2}/r$.
The declared functions are written with $|z|$, whose derivative sympy takes as zero at $z = 0$, the mean of the two sides.
Cooperstock and Tieu's plane is drawn with their fit in kpc; the slope of its cones departs from 45° by at most $4.8 \times 10^{-7}$, at $r = 10.1$ kpc, since $N/r$ stays below $7.6 \times 10^{-4}$ and $|\nu|$ below $4.1 \times 10^{-7}$ there.
Balasin and Grumiller's is drawn at $V_0 = c/2$, $r_0 = 1$, $R = 10\,r_0$, a speed far above a galaxy's, where $\nu < 0$ and $N < r$ make the cones wider than 45° away from the axis; the single mode at $\alpha = 1/2$, $k = 1$.
The embedding diagram is Balasin and Grumiller's tube $r = 5\,r_0$ at $t = 0$ from $z = -12\,r_0$ to $12\,r_0$: circles of circumference $2\pi\sqrt{25r_0^2 - N^2}$, widest at the plane where $N$ is smallest, and distance $e^{\nu/2}dz$ between them; the slice reads $N$ and $\nu$ as numbers along $z$, with $\partial_z\nu = -\partial_rN\,\partial_zN/r$.
Nearer the axis, at $r = 3\,r_0$, $N$ passes $r$ far from the plane at these values (it tends to $V_0(R - r_0)/c = 4.5\,r_0$ along every line of constant $r$), and there the circles of $\phi$ are closed timelike curves, the region Costa and coauthors describe.
The plane $z = 0$ embeds in flat space only out to about $3.3\,r_0$ at these values, beyond which $e^{\nu} < (d\sqrt{r^2 - N^2}/dr)^2$, so it is not the slice drawn.
The tube meets each plane $z = 0$ in one circle, a point of the drawn plane, so no spacetime diagram holds a moment of it.
The conformal diagram is not drawn: on each plane $z = 0$ the metric of the rays of no angular momentum, $-(r^2/(r^2 - N^2))c^2dt^2 + e^{\nu}dr^2$, has both coefficients finite and positive from the axis outward, and its conformal diagram is the half of Minkowski space's on one side of the axis.
The curvature figure draws the stored Ricci scalar of Balasin and Grumiller's chart, $8\pi G\rho/c^2$, along $r$ on the plane and at $z = 2\,r_0$, from `curvature.py`.
Every chart prints its Ricci scalar bare, with no "R =", since $R$ is Balasin and Grumiller's outer radius.
