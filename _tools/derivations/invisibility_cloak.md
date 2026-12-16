# Invisibility Cloak

Flat spacetime in the coordinates of the spherical cloak of John Pendry, David Schurig, and David R. Smith, Science 312, 1780 (2006), and of the cylindrical cloak of Steven A. Cummer, Bogdan-Ioan Popa, Schurig, Smith, and Pendry, Phys. Rev. E 74, 036621 (2006), with the medium given by the rule of Ulf Leonhardt and Thomas G. Philbin, New J. Phys. 8, 247 (2006), arXiv:cond-mat/0607418.
Each was read in full, Pendry, Schurig, and Smith through arXiv:2507.03354, Leonhardt and Philbin through their arXiv text, and Schurig, Pendry, and Smith, Opt. Express 14, 9794 (2006), through arXiv:physics/0607205.
The charts are written and checked by `invisibility_cloak.py`, the drawings by `invisibility_cloak_drawings.py`, and the page's own tests are `_tools/test_invisibility_cloak.py`.

## Step 1. The map and its letters

Pendry, Schurig, and Smith take the ball of radius $R_2$ of flat space into the shell $R_1 < r < R_2$, their (6), $r' = R_1 + r(R_2 - R_1)/R_2$.
Schurig, Pendry, and Smith write the same radii $a$ and $b$, their (12), and the page uses theirs: $a$ is the inner radius of the cloak and $b$ its outer radius, with one meaning on both charts.
The radius in flat space before the map is $R$, as in the History, so $r = a + R\,(b - a)/b$ and $R = b(r - a)/(b - a)$; the point $R = 0$ goes to the sphere $r = a$, where the map is singular.
The cylindrical cloak is the same map of the distance from the axis, $\rho = a + R\,(b - a)/b$ in Cummer and coauthors' (1) and (2) and in Leonhardt and Philbin's (11), with the axis going to the cylinder $\rho = a$; the conventions write the map through $b(\rho - a)/(b - a)$ alone, so that $R$ keeps one meaning on the page.

## Step 2. The metric

Flat space $-c^2dt^2 + dR^2 + R^2d\Omega^2$ pulled back through the map is

$ds^2 = -c^2dt^2 + [b/(b - a)]^2\left(dr^2 + (r - a)^2d\Omega^2\right)$ on $a < r < b$,

and $ds^2 = -c^2dt^2 + [b/(b - a)]^2\left(d\rho^2 + (\rho - a)^2d\phi^2\right) + dz^2$ on $a < \rho < b$ for the cylinder.
Allan Greenleaf, Matti Lassas, and Gunther Uhlmann printed the spherical one at $a = 1$, $b = 2$, $4\,dr^2 + 4(r - 1)^2d\Omega^2$, in Math. Res. Lett. 10, 685 (2003), arXiv:math/0302258, read in full.
The time is $x^0 = ct$ with $g_{tt} = -1$, factors of $c$ in the line element alone, as every chart of the site writes them.

## Step 3. The medium

Leonhardt and Philbin's (5) gives, in Cartesian coordinates $x^i$ of physical space, $\varepsilon^{ij} = \mu^{ij} = -\sqrt{-g}\,g^{ij}/g_{00}$ for a metric with $g_{0i} = 0$; their (8) divides by $\sqrt{\gamma}$ in other coordinates of physical space.
Their signature is $(+,-,-,-)$; the expression is unchanged under $g \to -g$, so it holds in the site's $(-,+,+,+)$.
The History and both conventions state the Cartesian form, as their (5) is stated.
`_medium` in `invisibility_cloak.py` takes $E = \partial x^i/\partial(r, \theta, \phi)$, writes $g^{ij}$ in Cartesian coordinates as $E g^{-1} E^T$ and $\sqrt{-g}$ as $\sqrt{-g_{\rm chart}}/\det E$, and holds the result at points to Schurig, Pendry, and Smith's (21), $[b/(b - a)][\delta^{ij} - (2ar - a^2)x^ix^j/r^4]$, to Pendry, Schurig, and Smith's radial value $[b/(b - a)](r - a)^2/r^2$ and tangential value $b/(b - a)$, their (7), to the determinant $[b/(b - a)]^3((r - a)/r)^2$, Schurig, Pendry, and Smith's (23), and for the cylinder to $(\rho - a)/\rho$, $\rho/(\rho - a)$ and $[b/(b - a)]^2(\rho - a)/\rho$, Cummer and coauthors' (1) and (2).
The control is the rule without its density factor, which fails.

## Step 4. The checks

`chart_check` holds each chart at five points of rational $0 < a < r < b$, in thirty digits and with no symbolic simplification, to: every component of the Riemann tensor zero; the spatial metric equal to $J^TJ$ for the map into Cartesian flat space, with $g_{tt} = -1$ and no cross terms; the medium of Step 3; Minkowski space at $a = 0$ and Greenleaf, Lassas, and Uhlmann's metric at $a = 1$, $b = 2$; and the image of a straight line of flat space solving the geodesic equations with the chart's Christoffel symbols.
Each runs beside a control that has to fail: the spherical line element with the scale left off its angular part, and the cylindrical one with $(\rho - a)^4$ in place of $(\rho - a)^2$, are curved; the map with no scale $b/(b - a)$ pulls back another metric; the rule without $\sqrt{-g}$ gives another medium; $a = 1/7$ is not Minkowski's metric and $b = 3$ is not the metric of 2003; a bent line is no geodesic.
The cylindrical line element with the scale left off $d\phi^2$ is a cone, flat away from its apex, so it can be no control for flatness.
`print_charts.py --metric invisibility_cloak --budget 240` prints both charts in 3 s, and `verify_metrics.py --metric invisibility_cloak` checks both.

## Step 5. Tags and regions

Both charts are flat, so the tags flat, vacuum, and conformally flat follow from them, and static, stationary, and four-dimensional from either.
`REGIONS` in `metric_tags.py` puts the two charts in two regions, since the spherical and the cylindrical cloak are two cloaks; the symmetry of each region is then left untagged, as the README asks.

## Step 6. The drawings

Every drawing is at $a = 1$, $b = 2a$, Greenleaf, Lassas, and Uhlmann's radii, so $b/(b - a) = 2$.
The spacetime diagrams are the planes of $t$ and $r$ ($\theta = \pi/2$, $\phi = 0$) and of $t$ and $\rho$ ($\phi = 0$, $z = 0$) over the shell, whose radial light rays are $ct \mp 2r$ constant, given as closed forms.
The embedding diagram is the equator at $t = 0$ of the spherical chart, and the plane $z = 0$ at $t = 0$ of the cylindrical chart: $g_{rr} - (d\varrho/dr)^2 = 0$ for the circumference radius $\varrho = 2(r - a)$, so each is a flat disc of radius $b$ whose centre is the whole circle $r = a$ of the equator (the whole circle $\rho = a$).
The conformal diagram is Minkowski's triangle of the plane of $t$ and $R$, with $p, q = \arctan(ct \mp R)$; each chart covers the strip $0 < R < b$, whose edge $R = 0$ is the image of $r = a$ (of $\rho = a$), and $R = b$ runs from $i^-$ to $i^+$.

## Step 7. No curvature figure

Every curvature scalar of both charts is zero, so the page has no curvature figure and no file for one; the README's "Curvature figures" names no table for a spacetime without one.
