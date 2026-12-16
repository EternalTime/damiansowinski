# The wormholes of phantom energy

Sergey Sushkov, "Wormholes supported by a phantom energy", Physical Review D 71, 043520 (2005), arXiv gr-qc/0502084, read in full from its text.
Francisco S. N. Lobo, "Phantom energy traversable wormholes", Physical Review D 71, 084011 (2005), arXiv gr-qc/0502099, read in full from its text.
O. B. Zaslavskii, "Exactly solvable model of a wormhole supported by phantom energy", Physical Review D 72, 061303 (2005), arXiv gr-qc/0508057, read in full from its text.
P. K. F. Kuhfittig, "Exactly Solvable Wormhole and Cosmological Models with a Barotropic Equation of State", Acta Physica Polonica B 47, 1263 (2016), arXiv 1408.4686, read in full from its text.
Francisco S. N. Lobo, Foad Parsaei, and Nematollah Riazi, "New asymptotically flat phantom wormhole solutions", Physical Review D 87, 084030 (2013), arXiv 1212.5806, read in full from its text.

## Step 1. The field equations

Every chart is Morris and Thorne's static, spherically symmetric form $ds^2 = -e^{2\Phi}c^2dt^2 + dr^2/(1 - b/r) + r^2d\Omega^2$, with the redshift function $\Phi$ and the shape function $b$.
The source is a fluid of energy density $\rho$ whose radial pressure is $p_r = w\rho c^2$ with $w < -1$, phantom energy, and whose tangential pressure $p_t$ is whatever Einstein's equations leave.
With the standard contraction and the mixed Einstein tensor, $G^t{}_t = -b'/r^2 = -8\pi G\rho/c^2$, $G^r{}_r = 8\pi Gp_r/c^4$ and $G^\theta{}_\theta = G^\phi{}_\phi = 8\pi Gp_t/c^4$, so the equation of state is $G^r{}_r = -wG^t{}_t$.
At the throat $r = r_0$, $b(r_0) = r_0$ and the radial equation gives $p_r(r_0) = -c^4/(8\pi Gr_0^2)$, so $b'(r_0) = 8\pi G\rho r_0^2/c^2 = -1/w$, which lies between $0$ and $1$ for every $w < -1$: phantom energy meets the flare out condition $b'(r_0) < 1$ on its own.
The page keeps $c$: each time term is $c^2dt^2$, $t$ a time, and every component is in the chart $x^0 = ct$.

## Step 2. The charts

Each chart covers one side of the throat, $r \ge r_0$, as Sushkov writes: "In order to cover the whole spacetime one have to use two copies of the coordinate system (1)."
`power_law` is Kuhfittig's family, his (12) to (16), with $e^{2\Phi} = (r/r_1)^l$ and $1 - b/r = ((w + 1)/(w + 1 + l))(1 - (r_0/r)^n)$, $n = (w + 1 + l)/w$.
Kuhfittig writes his normalising length $b_0$ and Zaslavskii writes $r_1$, and the page uses $r_1$ alone.
At $l = 0$ it is Lobo's wormhole of constant redshift function, his $b = r_0(r/r_0)^{-1/w}$, the one member flat far away, and at $l = -1$ it is Zaslavskii's, with $e^{2\Phi} = r_1/r$ and $p_t = -(1 + w)\rho c^2/4$.
`constant_density` is Sushkov's first model, his (17) to (21): $\rho = c^4/(8\pi G\kappa r_0^2)$ with $\kappa = -w$ for $r_0 \le r \le a$, so that $1 - b/r = (r - r_0)(r - r_-)(r_+ - r)/(3\kappa r_0^2r)$ with $r_- = -r_0 - r_+$, and $e^{2\Phi} = C\Psi(r/r_0)$, his (20) and (21).
Sushkov names his junction radius $r_1$, and the page names it $a$, the letter Lobo gives his, since $r_1$ is Kuhfittig's length on this page.
The chart is written in $r_0$ and $q = r_+/r_0$, Sushkov's $x_+$, with $w = -(1 + q + q^2)/3$, so that no square root appears and $r_+ = qr_0$.
`verify_metrics.py` reads a power factor by factor, each factor normalised by sympy to a positive leading term in the generator that sorts first, and of single letters only $p$, $q$, $x$, $y$ and $z$ sort before $r$; written in $r_+$, the factor $r_+ - r$ would be read as $-(r - r_+)$ under a fractional power, which is complex, and written in $q$ it keeps its sign.
At $r = a$ the region is joined to Schwarzschild's exterior with $2GM/c^2 = b(a)$, and $C$ is fixed by the join, $C\Psi(a/r_0) = 1 - b(a)/a$, so that $g_{tt}$ is continuous there, Sushkov's region II (22) and his matching conditions (23) and (24).
`finite_mass` is the wormhole of Lobo, Parsaei, and Riazi, their $b$ and $U$ with their $a = 1/w$: $b = r_0 + (r_0/w)(r_0/r - 1)$ and $e^{2\Phi} = (1 + r_0/(wr))^{1 - w}$, flat far away with $2GM/c^2 = r_0(1 - 1/w)$.
Their $a$ is the page's $1/w$, so the letter $a$ means Sushkov's join alone on this page.
$w$, $r_0$, $b$, $\Phi$, $r_1$ and $l$ mean one thing on all three charts.

## Step 3. The checks

`chart_check` in `phantom_wormholes.py` holds each chart at rational points, in thirty digits and with no symbolic simplification, to a diagonal mixed Einstein tensor with $G^t{}_t = -b'/r^2$, $G^\phi{}_\phi = G^\theta{}_\theta$ and $G^r{}_r = -wG^t{}_t$, beside the control $p_r = (w + 1/7)\rho c^2$, which has to fail.
Kuhfittig's family is held to his (14), to $g^{rr} = 0$ and $b'(r_0) = -1/w$ at the throat, beside the control $b'(r_0) = 1$; its member $l = 0$ to Lobo's $b$, to $g_{tt} = -1$, to $p_t = -(1 + w)\rho c^2/2$ and to $g_{rr} \to 1$ at $r = 10^{4000}\,r_0$, where $(r_0/r)^n$ has fallen far enough for the test; its member $l = -1$ to Zaslavskii's $e^{2\Phi} = r_1/r$ and $p_t = -(1 + w)\rho c^2/4$, each beside a control with the other member's value, and to $g_{rr} \not\to 1$ far away.
Sushkov's region is held to his $\rho_0$ (16) and his throat pressure (12), beside the control $\rho_0 = c^4/(8\pi Gr_0^2)$; to his factored (18), his $r_+$ (19), his (20) and (21), beside $\Psi$ multiplied by $r/r_0$; to $g^{rr} = 0$ at $r = r_+$, beside the control at $r = a$; and to the join, $-g_{tt}(a) = 1 - b(a)/a$ with $C$ fixed, beside $C = 1$.
The wormhole of Lobo, Parsaei, and Riazi is held to their $U$, beside $U^{1 + w}$, to their $b$, to the throat, and to $2GM/c^2 = r_0(1 - 1/w)$ in both $g_{tt}$ and $g_{rr}$ at $r = 10^{40}\,r_0$, beside the control $2GM/c^2 = r_0$.

## Step 4. Lobo's isotropic example

Lobo's Sec. III B writes a wormhole of isotropic pressure, his (32), and its metric fails the radial field equation $G^r{}_r = 8\pi Gp_r/c^4$, as Mauricio Cataldo, Luis Liempi, and Pablo Rodríguez state in their Sec. IV ("not consistent with Einstein equations").
No chart, no drawing and no number on the page comes from it.
Sushkov's second model, the Gaussian density of his (25), has a misprinted coefficient of the error function in (26) and (27), so the page quotes none of its numbers and draws none of it.

## Step 5. The drawings

All drawings are in units of $r_0$, $r_0 = 1$, and none of the four kinds is left out; `phantom_wormholes_drawings.py` draws them.
Each chart is drawn at one member: Kuhfittig's family at Lobo's wormhole, $l = 0$ and $w = -2$, so $n = 1/2$, $b = \sqrt{r_0r}$ and $g_{tt} = -1$, with $r_1 = r_0$, which is absent at $l = 0$; Sushkov's region at $q = 2$, so $w = -7/3$ and $b = r_0 + (r^3 - r_0^3)/(7r_0^2)$, joined at $a = 3r_0/2$ to Schwarzschild's exterior of $r_s = b(a) = 75r_0/56$, with $C = 16\cdot 3^{2/5}/567$, so $-g_{tt} = 3/28$ on the join from both sides; and the wormhole of Lobo, Parsaei, and Riazi at $w = -2$, with $g_{tt} = -(1 - r_0/(2r))^3$ and $2GM/c^2 = 3r_0/2$.
On each plane of $t$ and $r$ the metric is $-g_{tt}(-c^2dt^2 + dr_*^2)$ with $dr_*/dr = \sqrt{-g_{rr}/g_{tt}}$ and $r_* = 0$ on the throat.
For Lobo's wormhole $\cosh^4\theta = r/r_0$ turns the integrand into $4\cosh^4\theta\,d\theta$, so $r_* = 3\theta/2 + \sinh 2\theta + (\sinh 4\theta)/8$.
For the wormhole of Lobo, Parsaei, and Riazi $\cosh^2(\varphi/2) = r/r_0$ turns it into $(1 + \cosh\varphi)^3/(2\cosh^2\varphi)\,d\varphi$, so $r_* = (\tanh\varphi + 3\,\mathrm{gd}\,\varphi + 3\varphi + \sinh\varphi)/2$, with the Gudermann function $\mathrm{gd}\,\varphi = 2\arctan(\tanh(\varphi/2))$.
Both closed forms agree with quadrature to $10^{-10}$, and `null_rays.py --verify` holds every ray of both views to $ct \mp r_*$.
Sushkov's region has no closed form: in $r = r_0(1 + u^2)$ the integrand $2\sqrt{7r/((r + 3r_0)(2r_0 - r)C\Psi)}$ is finite on the throat, its quadrature gives $r_*(a) = 2.7708\,r_0$, and beyond the join $r_*$ continues as Schwarzschild's $r + r_s\ln(r/r_s - 1)$, matched at $r = a$; the rays of its spacetime diagram are traced from the published metric.
Each spacetime diagram is one side of the throat, $r \ge r_0$, with $g^{rr} = 0$ marked on the throat at the left edge; Sushkov's runs from the throat to the join, $r_0 \le r \le 3r_0/2$, and $ct$ from $-r_0/2$ to $r_0/2$, at 1:1.
Every $r_*$ runs from $0$ on the throat to infinity far away, so each conformal diagram is the full diamond $p, q = \arctan((ct \mp r_*)/L)$, the throat its vertical middle line and the second side its reflection, with no horizon, each map checked against the published chart at four thousand random points.
$L$ spreads the radii across the side: $2r_0$ for Lobo's wormhole, $r_*(a)$ for Sushkov's, which puts the join on $X = \pi/2$, and $4r_0$ for the wormhole of Lobo, Parsaei, and Riazi, where $-g_{tt} = 1/8$ on the throat, so that $r_*$ grows quickly near it.
Sushkov's conformal diagram is checked against the published `constant_density` chart inside the join and against the published spherical chart of `schwarzschild` at $r_s = 75r_0/56$ beyond it, after the check that $g_{tt}$ is one value on the join from both sides.
The embedding diagram has three views, the slice $t = 0$ on the equator of each member, both sides from the one chart: Lobo's is $z = (4r_0/3)\sqrt{\sqrt{r/r_0} - 1}\,(\sqrt{r/r_0} + 2)$, growing as $r^{3/4}$, faster than Flamm's $\sqrt r$, since $b = \sqrt{r_0r}$ grows without bound; Sushkov's phantom energy meets Flamm's paraboloid of $r_s = 75r_0/56$ with one tangent at $r = a$, since $b$ and so $g_{rr}$ are continuous there; and the wormhole of Lobo, Parsaei, and Riazi has $dz/dr = \sqrt{r_0(3r - r_0)/((r - r_0)(2r - r_0))}$.
Each moment appears on the spacetime and conformal diagrams of its own member.
The curvature figure plots the stored Kretschmann scalars of the three members, never recomputed: Lobo's wormhole, $K = 9r_0/(2r^5)$ exactly, which `curvature.py` checks at five radii; Sushkov's phantom energy, finite from the throat to the join; and the wormhole of Lobo, Parsaei, and Riazi, $81/(16r_0^4)$ on the throat and tending to Schwarzschild's $12r_s^2/r^6$ with $r_s = 3r_0/2$ far away.
