# Kol's double cone

## Sources and charts

Barak Kol's hep-th/0206220v3, equation (5.1), gives the cone over $S^2 \times S^2$ in five dimensions, both spheres of squared radius $\rho^2/3$, and equation (6.1) the cone over $S^m \times S^n$ in $D = m + n + 1$ dimensions,

$$ds^2 = d\rho^2 + \frac{\rho^2}{D-2}\left[(m-1)\,d\Omega_m^2 + (n-1)\,d\Omega_n^2\right],$$

which at $m = 2$, $n = D - 3$ is the double cone of the black string and the black hole, with $\rho$ the distance from the tip.
His review hep-th/0411240v2, equation (3.21), prints the same form and says that $\rho$ measures the distance from the tip.
Vadim Asnin, Kol and Michael Smolkin's hep-th/0607129v1, equation (1.1), write the 2-sphere of Euclidean time as $d\chi^2 + \cos^2\chi\,dt^2$, and Kol and Toby Wiseman's hep-th/0304070v2, equation (4), print the six dimensional cone over $S^2 \times S^3$ with the factors $1/4$ and $1/2$.
Kol's hep-th/0502033v3, equation (3.8), gives the Lorentzian section, $d\chi^2 - \cos^2\chi\,dt^2$ in place of the round 2-sphere.
It prints the range of $\chi$ as $-\pi \le \chi \le \pi$ and says that $g_{tt}$ vanishes at the boundaries of $\chi$, the horizon; $g_{tt} = -\rho^2\cos^2\chi/(D - 2)$ vanishes at $\chi = \pm\pi/2$, so the charts take $\chi \in (-\pi/2, \pi/2)$, as Roberto Emparan and Nidal Haddad's 1109.1983v1, equation (4.4) at $p = 0$, Emparan and Ryotaku Suzuki's 1905.01062v3, section 2.1, and Emparan, Mikel Sanchez-Garitaonandia and Marija Tomašević's 2411.14998v3, equation (5.1), have it.
Emparan and Suzuki say that the two components of the horizon meet at $\rho = 0$.

The four charts are the Euclidean and the Lorentzian section in five and in six dimensions, `euclidean_five`, `euclidean_six`, `lorentzian_five` and `lorentzian_six`, each in the order $(t, \rho, \chi, \ldots)$ so that the sections can be read side by side.
The cone has no length of its own, so no chart has a parameter.
$t$ keeps one letter in both sections, as the History and Asnin, Kol and Smolkin have it: an angle of period $2\pi$ in the Euclidean section, which closes the 2-sphere smoothly at $\chi = \pm\pi/2$, and a dimensionless time in the Lorentzian one, which no factor of $c$ multiplies.
The angular 3-sphere of six dimensions is written in $(\psi, \theta, \phi)$, as on the live pages of Tangherlini's black hole.
The spacetime's `signature` is $(-,+,\ldots,+)$, the form the other pages of several dimensions have, and each chart's convention states its own, so the two Euclidean conventions give $(+,\ldots,+)$.

## Checks

`kol_cone.py`'s `check_chart` holds each printed chart to Kol's (6.1) at $D = 5$ or $6$, to a vanishing Ricci tensor and Ricci scalar, to $K = 4(D-2)(D-3)^2/((D-4)\rho^4)$, which is $48/\rho^4$ in five dimensions and $72/\rho^4$ in six, and the Lorentzian chart to the Euclidean one with the sign of $g_{tt}$ reversed, at five rational points in forty digits.
`verify_metrics.py --metric kol_cone` then checks every published value of the four charts against sympy and for its dimensions.
Kol and Wiseman's equation (8) prints $48/\rho^4$ for the cone of six dimensions; the computation gives $72/\rho^4$, and the page uses no number from their equation (8).

The base of the cone, of $D - 1$ dimensions, needs Ricci curvature $D - 2$ for the cone to be Ricci flat; the 2-sphere of squared radius $1/(D-2)$ has Ricci curvature $D - 2$, and so does the $(D-3)$-sphere of squared radius $(D-4)/(D-2)$.
`_tools/test_kol_cone.py` holds that, the linear mode of the History and its exponent $s$, the critical dimension ten, and the Kretschmann scalar in general $D$.

## Drawings

The Euclidean charts are Riemannian, with no null direction, so they have no spacetime diagram, `NOT_DRAWN` in `null_rays.py` through `kol_cone_drawings.py`.
Each Lorentzian chart draws the plane of $t$ and $\rho$ at $\chi = 0$, $\theta = \pi/2$, $\phi = 0$, and $\psi = \pi/2$ in six dimensions.
The reflections $\chi \to -\chi$ and $\theta \to \pi - \theta$ fix that plane, so its null curves are null geodesics: the metric there is $d\rho^2 - \rho^2dt^2/(D - 2)$, and $\rho = \rho_0e^{\pm t/\sqrt{D-2}}$.
The cone has no length, so $\rho$ is drawn in units of any length $\ell$, and the light cones of the plane are the same at every $\rho$ up to that scale.
The horizon $\chi = \pm\pi/2$ meets the plane only at the tip, and the caption says where it lies.

No conformal diagram is drawn, `NOT_DRAWN` in `conformal.py`.
Kol's cone is the local geometry of the pinch, valid near its tip on a scale small against the circle, as Kol and Emparan, Sanchez-Garitaonandia and Tomašević take it, and its sources give it no global completion; a compactification would draw a boundary at large $\rho$ that no merger spacetime has.

The embedding diagram has one view for each dimension: the surface of $\rho$ and $\phi$ at $t = 0$ through $\chi = 0$ in the Lorentzian chart, the moment of time symmetry, which the Euclidean section shares.
Its metric is $d\rho^2 + \rho^2d\phi^2/3$ in five dimensions and $d\rho^2 + \rho^2d\phi^2/2$ in six, a cone whose circles have radius $\rho/\sqrt{3}$ or $\rho/\sqrt{2}$ and whose height climbs as $\sqrt{2/3}\,\rho$ or $\rho/\sqrt{2}$, with its apex at the tip.
Each moment is the line $t = 0$ on its own dimension's spacetime diagram, and `exceptions/kol_cone.json` says that the other dimension's moment is another member of the family.

The curvature figure draws $K$ against $\rho/\ell$ from the stored scalars of the Lorentzian charts, five and six dimensions on one logarithmic panel from $10^{-1}$ to $10^5$, where each curve is cut within $(k/10^5)^{1/4}\ell$ of the tip, $0.148\ell$ for $k = 48$ and $0.164\ell$ for $k = 72$.
The Euclidean charts store the same $K$, and every chart's Ricci scalar is zero, which `curvature.py` checks.
