# Black Universe

The regular black holes and wormholes of a phantom scalar field of Kirill A. Bronnikov and Julio Cesar Fabris, Phys. Rev. Lett. 96, 251101 (2006), arXiv:gr-qc/0511109, read in full from its arXiv text.
The charts are written and checked by `black_universe.py`, the drawings by `black_universe_drawings.py`, and the page's own tests are `_tools/test_black_universe.py`.

## Step 1. The source and its letters

Bronnikov and Fabris write $ds^2 = A\,dt^2 - d\rho^2/A - r^2d\Omega^2$, their (2), with the action's kinetic term of sign $\varepsilon$, $\varepsilon = -1$ for a phantom field.
The page takes the signature $(-,+,+,+)$, $ds^2 = -A\,c^2dt^2 + d\rho^2/A + r^2d\Omega^2$.
Their example, (11) to (14), has $r = \sqrt{\rho^2 + b^2}$, $\phi = \sqrt{2}\arctan(\rho/b)$, $A/r^2 = c/b^2 + 1/r^2 + (\rho_0/b^3)[b\rho/r^2 + \arctan(\rho/b)]$ and the potential (12), which (14) writes as a function of $\phi$.
Their constant $c$ is written $k$, since $c$ is the speed of light on the site, and the shared convention says so.
The scalar field is $\phi$, so the azimuth is $\varphi$, as the charts of `mtz_black_holes` and `chamseddine_volkov_monopole` write it beside a scalar field.
In units of $c^2/\sqrt{8\pi G}$ for $\phi$ and of an inverse square length for $V$, Einstein's equations read $G_{\mu\nu} = -\partial_\mu\phi\,\partial_\nu\phi + \tfrac{1}{2}g_{\mu\nu}(\partial\phi)^2 - g_{\mu\nu}V$.

## Step 2. A held with its slope

The first integral (7), $d(A/r^2)/d\rho = 2(\rho_0 - \rho)/r^4$, is $dA/d\rho = 2(\rho(A - 1) + \rho_0)/(\rho^2 + b^2)$.
`HELD` and `RATES` in `verify_metrics.py` hold $A$ as a function of $\rho$ with that slope, which the reader checks against $A$'s definition, so every value is a rational function of $A$, $\rho$, $b$ and $\rho_0$, with $k$ inside $A$ alone.
The printer is handed the same slope through `reduce`, which writes every derivative of $A$ by it, and groups each numerator by the powers of $A$.
The Kretschmann scalars are 252 and 233 characters, so they are printed whole.

## Step 3. The two charts and their checks

`quasiglobal` is the family with $b$, $k$ and $\rho_0$ free; "quasiglobal" is Bronnikov, Dehnen, and Melnikov's name for $\rho$ (Gen. Relativ. Gravit. 39, 973 (2007)).
`asymptotically_flat` is its members flat as $\rho \to +\infty$, $2bk = -\pi\rho_0$, written in $b$ and the mass $m = \rho_0/3$, as Bronnikov and Fabris state below their (13).
`chart_check` holds each chart at five points in thirty digits to:

- Einstein's equations with the phantom field and the potential (12); the controls are a canonical field and the potential with $\rho_0$ doubled, both of which fail.
- (14) against (12); the control reverses $\rho_0$.
- the slope of $A$ against its definition; the control reverses $\rho_0$.
- the regularity of both scalars: written in $A$, their denominators are powers of $\rho^2 + b^2$ alone; the control is the scalar at $b = 0$, whose denominator vanishes at $\rho = 0$.
- in the quasiglobal chart, $A(0) = 1 + k$, the symmetric members $\rho_0 = 0$ with $V = -3k/b^2$ at both ends, $V(\pm\infty) = -(6bk \pm 3\pi\rho_0)/(2b^3)$, the photon sphere $d(A/r^2)/d\rho = 0$ at $\rho = \rho_0$, and Ellis and Bronnikov's published chart at $k = \rho_0 = 0$.
- in the flat chart, $A = 1 - 2m/\rho$ far away, $V = \Lambda = 9\pi m/b^3$ and $A \to -\Lambda\rho^2/3$ as $\rho \to -\infty$ (taken in 150 digits, since terms near $10^{41}$ cancel at $\rho = 10^{40}$), $A(0) = 1 - 3\pi m/(2b)$, the photon sphere at $\rho = 3m$, one simple horizon for $m > 0$ and none for $m < 0$ on a grid of 801 points, $\rho$ a time beyond the horizon, and Schwarzschild's published chart at $b = 10^{-12}$ on $\rho > 0$ in eighty digits.

The horizon lies at a negative $\rho$ for $3\pi m < 2b$ and at a positive one for $3\pi m > 2b$, as $A(0)$ says; the check holds the side at each point, and the flat chart's convention says so.

## Step 4. The drawn member

Every drawing is at $m = 1$ and $b = 2m$, so $3\pi m > 2b$ and the least sphere lies beyond the horizon $\rho_h = 1.6102m$, in the Kantowski-Sachs region, where it is a bounce of $r$; in the quasiglobal chart the same member has $k = -3\pi/4$ and $\rho_0 = 3m$.
Both charts are drawn at that one member, so the moment $t = 0$ of the embedding diagram lies on every spacetime and conformal diagram.
The tortoise coordinate $r_* = \int d\rho/A$ has no closed form; it is a quadrature with the pole at $\rho_h$ taken out, normalised so that $r_* \to 0$ as $\rho \to -\infty$, and the conformal checks hold its slope to $1/A$.

## Step 5. The conformal diagram

Bronnikov and Fabris, p. 4: "it has a Schwarzschild-like causal structure, but the singularity r = 0 in the Carter-Penrose diagram is replaced by r = ∞".
With $r_* \to 0$ at $\rho \to -\infty$, Kruskal and Szekeres's cells I, II, IV and I' of the one root $\rho_h$ put the de Sitter infinity on $p + q = \pm\pi/2$, the straight lines where Schwarzschild's singularity lies; it is drawn with the class of null infinity, as de Sitter's spacelike infinity is on the de Sitter page.
Each chart is checked against its own published metric in each cell.

## Step 6. The embedding diagram

The slice $t = 0$ outside the horizon has $g_{\rho\rho} - (dr/d\rho)^2 = 1/A - \rho^2/r^2$, positive on $(\rho_h, \infty)$ with least value 0.58, and joins a second exterior at the bifurcation sphere, as Schwarzschild's does.
The horizon is no algebraic root, so `Slice.horizon_between` finds it in eighty digits.
`Slice._local` evaluated a metric of sines and cosines at such a root in mpmath; it now does the same for an arctangent, a one-line change in `embedding.py`.
Beyond the horizon $g_{\rho\rho} < 0$, and a slice of constant $t$ is no moment of space.

## Step 7. The curvature figure

Both published scalars of the flat chart against $\rho$ from $-6m$ to $6m$, with the quasiglobal chart's checked equal at the same member.
The Kretschmann scalar tends to $8\Lambda^2/3$ and the Ricci scalar to $4\Lambda$ as $\rho \to -\infty$; the Ricci scalar changes sign once, at $\rho = 3.54m$.

## Not drawn

Nothing is left out; no view is a movie.
