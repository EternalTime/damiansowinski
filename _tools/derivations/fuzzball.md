# The fuzzball geometries: derivation notes

The page holds three charts: the geometry of D1 and D5 branes wound on a circle with a circular profile, from Oleg Lunin and Samir D. Mathur, Nucl. Phys. B 623, 342 (2002), hep-th/0109154; the same geometry in the frame of the fundamental string, from Lunin and Mathur, Nucl. Phys. B 610, 49 (2001), hep-th/0105136; and the naive geometry of the branes, the first at $a = 0$, each read from its arXiv text.
Every chart is a metric on the six dimensions $(t, y, r, \theta, \phi, \psi)$ in the signature $(-,+,+,+,+,+)$, with $y \sim y + 2\pi R$ around the circle of radius $R$ and the 4-torus of type IIB supergravity reduced.
$Q_1$ and $Q_5$ are the charges of the D1 and D5 branes as lengths squared, $a$ is the rotation parameter, a length, and $f = r^2 + a^2\cos^2\theta$; these are the letters of the History, and no other letter stands for any of them.
`fuzzball.py` beside this file holds the charts and their checks, and `fuzzball_drawings.py` the drawings.

## The charts and their sources

- `d1d5_circle`, "Lunin-Mathur, Circular Profile": Lunin and Mathur (2002), eqs. (2.10)-(2.11), the metric of six dimensions with $h = \sqrt{(1 + Q_1/f)(1 + Q_5/f)}$.
  It is the harmonic form of Oleg Lunin, Juan Maldacena, and Liat Maoz, hep-th/0212210, eq. (A.2), $ds^2 = h^{-1}(-(c\,dt - A)^2 + (dy + B)^2) + h\,d\mathbf{x}^2$ with $A = -a\sqrt{Q_1Q_5}\sin^2\theta\,d\phi/f$ and $B = -a\sqrt{Q_1Q_5}\cos^2\theta\,d\psi/f$, on flat space of four dimensions in the oblate coordinates $d\mathbf{x}^2 = f(dr^2/(r^2 + a^2) + d\theta^2) + (r^2 + a^2)\sin^2\theta\,d\phi^2 + r^2\cos^2\theta\,d\psi^2$.
  In ten dimensions the 4-torus has the string metric $\sqrt{f_1/f_5}\,dz_i\,dz_i$, $f_1 = 1 + Q_1/f$, $f_5 = 1 + Q_5/f$, and the dilaton is $e^{2\Phi} = f_1/f_5$, so the dilaton of six dimensions, $e^{-2\Phi}\sqrt{\det g_{T^4}}$, is 1: the metric is the Einstein metric and the string metric of six dimensions at once.
- `fp_circle`, "Fundamental String, Circular Profile": Lunin and Mathur (2001), eq. (3.10) with $\alpha = \beta = 1$, the string metric of a fundamental string wound on the circle with a circular wave running along it.
  Their $2A^2$ is the charge of the winding and their $2B^2$ that of the momentum, which the dualities of Lunin and Mathur (2002), section 2, turn into $Q_5$ and $Q_1$, so the chart is written with $2A^2 = Q_5$, $2B^2 = Q_1$, and $4aAB = 2a\sqrt{Q_1Q_5}$; the dilaton is $e^{2\Phi} = f/(f + Q_5)$ and the 2-form $B_{ty} = -Q_5/(f + Q_5)$, $B_{t\phi} = -B_{y\phi} = a\sqrt{Q_1Q_5}\sin^2\theta/(f + Q_5)$.
  The text file's rendering of (3.10) runs the fractions together, so the chart as written here is held to the field equations below rather than to the rendering alone.
- `naive_d1d5`, "Naive D1-D5 Geometry": Lunin and Mathur (2002), eq. (4.26), $ds^2 = -h^{-1}(c^2dt^2 - dy^2) + h(dr^2 + r^2d\Omega_3^2)$, $h = \sqrt{(1 + Q_1/r^2)(1 + Q_5/r^2)}$, the D1-D5 chart at $a = 0$ with the Hopf angles of the 3-sphere.

The geometries of a general profile $\vec F(v)$, Lunin and Mathur's (2002) eq. (4.13) and the chiral null model of their (2001) eq. (4.3), hold free functions of five coordinates; their curvature cannot be printed as components, so no chart holds them and the History describes them.

## The checks

`check_chart` lifts each chart to ten dimensions on the 4-torus and holds it to the equations of type IIB supergravity in the string frame at two sets of parameters and three events off the axes, with every derivative of the metric taken exactly by sympy and the curvature summed in forty digits; each residual is below $10^{-30}$.

- D1-D5 and naive: $R_{MN} + 2\nabla_M\nabla_N\Phi = \frac{e^{2\Phi}}{4}(F_{MPQ}F_N{}^{PQ} - \frac{1}{6}g_{MN}F^2)$, $R + 4\Box\Phi - 4(\partial\Phi)^2 = 0$, and $\nabla_MF^{MNP} = 0$, with $F = d(f_1^{-1}(c\,dt - A)\wedge(dy + B)) + \star_4df_5$, the star that of $d\mathbf{x}^2$ oriented by $(r, \theta, \phi, \psi)$.
  The opposite sign of the magnetic part leaves residuals of order $10^{-1}$ at $a \neq 0$, so the check fixes it.
- FP: $R_{MN} + 2\nabla_M\nabla_N\Phi - \frac{1}{4}H_{MPQ}H_N{}^{PQ} = 0$, $R + 4\Box\Phi - 4(\partial\Phi)^2 - \frac{1}{12}H^2 = 0$, and $\nabla_M(e^{-2\Phi}H^{MNP}) = 0$; the 2-form with $B_{t\phi}$ of the other sign fails.

`_tools/test_fuzzball.py` holds the published charts to the sources and the page's statements to the geometry: on the plane $\theta = \pi/2$ near the circle of the profile the surface of $r$ and $y$ is $\sqrt{Q_1Q_5}\,dr^2/a^2 + r^2dy^2/\sqrt{Q_1Q_5}$, so the circle closes smoothly for $a = \sqrt{Q_1Q_5}/R$ and with the opening angle $2\pi/n$ for $a = \sqrt{Q_1Q_5}/(nR)$; with $h = \sqrt{Q_1Q_5}/f$ and $\psi = \psi' + ay/\sqrt{Q_1Q_5}$, $\phi = \phi' + at/\sqrt{Q_1Q_5}$ the chart is global anti-de Sitter space of three dimensions times a round 3-sphere, both of radius $(Q_1Q_5)^{1/4}$, as in Mathur, Fortsch. Phys. 53, 793 (2005), eqs. (5.132)-(5.136).

## The drawings

Every drawing takes $Q_1 = Q_5$, with $(Q_1Q_5)^{1/4}$ the unit of length, and the smooth geometry $a = (Q_1Q_5)^{1/4}/2$, $R = 2(Q_1Q_5)^{1/4}$.

- Spacetime diagrams. The D1-D5 chart's plane of $t$ and $r$ on the axis $\theta = 0$, with $y$, $\phi$ and $\psi$ fixed, has the metric $-c^2dt^2/h + h\,dr^2$, $h = 1 + 1/(r^2 + a^2)$, and the null geodesics with no momentum along $y$, $\phi$ and $\psi$ keep to it, since every component is even in $\theta$ about the axis and $g_{ty} = g_{t\psi} = 0$ there; $r = 0$ on the axis is the centre of the disc $r = 0$, through which a ray passes.
  The frame of the string has $g_{ty} \neq 0$, and with $y$ divided out its plane on the axis has the quotient metric $(-c^2dt^2/h + h\,dr^2)/h$, the same light cones, so it has no diagram of its own, and off the axis $g_{t\phi}$ turns every ray in $\phi$.
  The naive geometry's plane is drawn at $\theta = \pi/4$; every $\theta$ gives the same plane.
- Conformal diagrams. On the axis $r_* = r + \arctan(r/a)/a$ is finite at $r = 0$, so the plane is a triangle with the centre of the cap on its left edge, and the frame of the string's plane is checked against the same map; in the naive geometry $r_* = r - 1/r$ runs to $-\infty$ at $r = 0$, so the plane is a diamond with the horizon of zero area on its two left edges, as the extreme Reissner-Nordström exterior is drawn.
- Embedding diagrams. The surfaces of $r$ and $y$ at $t = 0$ on the plane $\theta = \pi/2$, where $g_{y\psi} = g_{\psi\psi} = 0$, so each slice sweeps $y = 2\psi$ and $\psi$ moves nothing there.
  The circle of $y$ has the radius $R/\sqrt{h} = 2r/\sqrt{r^2 + 1}$ in both geometries; the distance along $r$ is $\sqrt{h}\,r\,dr/\sqrt{r^2 + a^2}$ in the circular one, where $d\rho/ds = 2\sqrt{r^2 + a^2}/(r^2 + 1)^2$ is 1 at $r = 0$ and below 1 beyond, so the cap embeds whole and closes smoothly, and $\sqrt{h}\,dr$ in the naive one, a throat of infinite length drawn down to $r = 0.05$.
- The moment $t = 0$ of each embedding is marked on the spacetime and conformal diagrams of its chart.
