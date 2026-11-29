# Thick walls: derivation notes

The page holds eight charts of walls of scalar field in five dimensions, seven spacetimes in all, each with its warp factor in closed form.
Each source sets its own units; the page writes the thickness of every wall as $\delta$, the radius of the anti-de Sitter space far from a flat wall as $L$ where it is free, reads $t$ as a time and every other coordinate as a length, and keeps $c$ in the line element, with $g_{tt}$ dimensionless.
The speed of light keeps the letter $c$, so Gremm's $c$ is written $1/\delta$.
`thick_walls.py` beside this file holds the charts and their checks, and `thick_walls_drawings.py` the drawings.

## The charts and their sources

- `gremm`, "Gremm, Proper Distance": M. Gremm, Phys. Lett. B 478, 434 (2000), hep-th/9912060, eqs. (2.1), (2.7), (2.9), and (2.10).
  The superpotential is $W = 3bc\sin(\sqrt{2/3b}\,\phi)$, the warp factor $A = -b\ln(2\cosh cr)$, and the scalar $\phi = \sqrt{6b}\arctan\tanh(cr/2)$, for the action $\tfrac{1}{4}R - \tfrac{1}{2}(\partial\phi)^2 - V$, so $4\pi G_5 = 1$ and $G_{ab} = 2T_{ab}$.
  The printed potential (2.8) has the cosine with a minus sign in the preprint's second version; $V = \tfrac{1}{8}W_\phi^2 - \tfrac{1}{3}W^2$ of his (2.5) is $\tfrac{3b}{8\delta^2}[(1 - 4b) + (1 + 4b)\cos(\sqrt{8/3b}\,\phi)]$, with a plus sign, and the field equations hold with that one alone.
- `gremm_conformal`, "Gremm, Conformally Flat": his (3.3), the warp factor $1/(4 + c^2z^2)$ at $b = 1$, with every coordinate halved so that the metric on the wall is $-c^2dt^2 + dx_i^2$, and $L = \delta$.
  It is eq. (4.16) of C. Csáki, J. Erlich, T. J. Hollowood, and Y. Shirman, Nucl. Phys. B 581, 309 (2000), hep-th/0001033, at $\alpha = 3/2$, with $k = 1/L$.
  The scalar is $\tfrac{\sqrt{6}}{2}\arctan(z/L)$, since $\arctan\sinh u = 2\arctan\tanh(u/2)$ and $z = L\sinh(r/L)$.
- `dewolfe`: O. DeWolfe, D. Z. Freedman, S. S. Gubser, and A. Karch, Phys. Rev. D 62, 046008 (2000), hep-th/9909134, eqs. (46) to (48), with $\delta = 1/\beta$ and $1/L = 4\kappa^2/9$, in the units of Gremm's action.
  The slope $h = -A' = \tanh(r/\delta)(3 - \tanh^2(r/\delta))/2L$ has $h' = 3\,\mathrm{sech}^4(r/\delta)/2\delta L$.
- `csaki`: eq. (4.18) of Csáki and coauthors at $\alpha = 3/2$, with $k = 1/L$ and $\mu = 1/\delta$.
  Their Sec. 2 makes any wall with $A'' \le 0$ from one real scalar; here $(\partial_z\phi)^2 = 3U''/2U$ in the units of Gremm's action, positive everywhere.
- `double_wall`: A. Melfo, N. Pantoja, and A. Skirzewski, Phys. Rev. D 67, 105003 (2003), gr-qc/0211081, eqs. (36) to (38), in units $8\pi G_5 = 1$, which is $\kappa = 1$; the page prints the scalar divided by $\sqrt{2}$ and the potential divided by 2, the same wall with $\kappa = 2$.
  The thickness and the radius of the anti-de Sitter space far away are both $\delta$ ($1/\alpha$ there), and $s = 1$ is Gremm's wall for $b = 1$.
  The name $q = (z/\delta)^{2s - 2}$ keeps every printed value finite on the middle of the wall.
- `bloch`: D. Bazeia and A. R. Gomes, JHEP 05 (2004) 012, hep-th/0403141, eqs. (2.6), (2.7), and (2.14) to (2.18), in the units of Gremm's action, with lengths restored so that $\delta$ is the thickness.
  Their parameter $r$ is written $\rho$, $L = 9\rho\delta/2$, and at $\rho = 1/2$ the second scalar vanishes and the wall is the chart `dewolfe` with $L = 9\delta/4$.
- `ds_slices`: A. Wang, Phys. Rev. D 66, 024024 (2002), hep-th/0201051, eqs. (1) and (5), in units $8\pi G_5 = 1$, with $\delta = 1/\beta$, its scalar and potential rescaled to $\kappa = 2$ in the same way.
- `ads_slices`: his eqs. (34) and (35), rescaled to $\kappa = 2$ too.

Not charted: Gremm's walls of hep-th/0002040, whose curvature is infinite on both sides; the walls of S. Kobayashi, K. Koyama, and J. Soda with curved slices, hep-th/0107025, whose scalars are numerical; the family (4.16) of Csáki and coauthors for other $\alpha$, whose source is no canonical scalar for $\alpha < 3/2$ and whose curvature is unbounded for $\alpha > 3/2$; the asymmetric wall of O. Castillo-Felisola, A. Melfo, N. Pantoja, and A. Ramírez, hep-th/0404083, whose warp factor holds an exponential integral.

Every chart is conformally flat, and `metric_tags.py` decides its eight tags over all of them; the flat walls and the anti-de Sitter slices have the timelike translation, and de Sitter slices are static in the patch of each of their own observers.

## The checks

`chart_check` in `thick_walls.py` runs in `print_charts.py` before anything is written, in forty digits at points on both sides of the wall, independently of the printed tensors.
Each chart is held to its source's warp factor, to $G_{ab} = \kappa T_{ab}$ with its source's scalars and potential, in units $\kappa = 2$ and, for the three whose source prints $\kappa = 1$, in those too, to the wave equation of every scalar, to the first order equations $A' = -W/3$ and $\phi' = W_\phi/2$ where the source has a superpotential, to $R = -20/L^2$ far from a flat wall, and to a vanishing Weyl tensor.
`gremm_conformal` is the proper distance chart at $b = 1$ pulled back, `double_wall` at $s = 1$ is `gremm_conformal` with its scalar and potential, and `bloch` at $\rho = 1/2$ is `dewolfe`.
The thin wall limit is in `_tools/test_thick_walls.py`: at fixed $L$ and fixed $r$, the warp factors of `gremm` and `dewolfe` over their values in the middle tend to $e^{-|r|/L}$, Randall and Sundrum's, as $\delta$ goes to zero, and that of `csaki` to $1/(1 + |z|/L)$.
The Bloch brane has $\rho < 1/2$, so $\delta > 4L/9$ there.

The printed values are rational in the names a chart declares: the warp factor $a$ or its inverse $U$, the tangent $T$, and $S$, the square of the hyperbolic secant, or $h$ and $k$, the slope of $-\ln a$ and its derivative.
$S$ and $k$ stand only for the slopes of $T$ and $h$, and their own slopes are in no tensor, so no relation between the names is ever asked for.

## The drawings

Units of $\delta$, with $b = 1$, $L = \delta$ in the charts where $L$ is free, $s = 3$, $\rho = 1/5$, $n = 1/2$ for the de Sitter slices, and $n = 2$ for the anti-de Sitter slices.

The spacetime diagram of each chart is its plane of $t$ and the coordinate across the wall.
In the conformally flat coordinate every ray is at 45 degrees, and in the proper distance the cones close as the warp factor falls.

The conformal diagram of the flat walls is drawn once, for Gremm's wall, since each is flat space times a factor: Minkowski's diamond, its edges horizons that light reaches at the affine parameter $\int a\,dr = \pi\delta/4$.

Wang's wall at $n = 1/2$ is $8\delta^2/(1 + (X\cdot X)^2)$ times flat space of five dimensions, with the wall outside the light cone of a point: the slices have the radius $2\delta$, $\rho = e^{z/2\delta}$ is the distance from the point in units of it, and $a^2 = 2\rho^2/(1 + \rho^4)$.
The factor is smooth on the light cone and inside it, and over the Einstein static universe it is $8\delta^2/(\cos^2p\cos^2q + \sin^2p\sin^2q)$, smooth past null infinity too, so the continuation is drawn in the half strip $0 < X < \pi$, with walls at $T = k\pi$ and a region without a wall beyond each horizon.
This is the even case of Wang's statement, $1/n = 2$.

The anti-de Sitter slices have no conformal diagram, since the plane of $t$ and $z$ at constant $x_3$ bends and light sent along it leaves it; the plane is drawn as a spacetime diagram with its null lines.

The embedding diagrams draw the surface of the coordinate across the wall and $x_1$ at $t = 0$, a strip of width $2\pi\delta$ rolled up.
$|d\rho/dr| \le 1$ on every flat wall drawn and on the de Sitter wall, so each lies in flat space; the anti-de Sitter wall at $n = 2$ has $d\rho/dr = \tan(z/\delta)$ with a strip of width $\pi\delta$, and its surface is drawn out to $|z| = \pi\delta/4$, where that is 1.
The de Sitter wall's surface closes to a point at each horizon, a finite distance from the wall, with $|d\rho/dr| \to n$.

The curvature figure is the stored Kretschmann and Ricci scalars of each wall across it, on linear scales, finite everywhere.

The moment $t = 0$ of each embedding is marked on the diagrams of its own wall, and `exceptions/thick_walls.json` states why it is on no other.
