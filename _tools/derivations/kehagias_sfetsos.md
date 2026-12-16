# The Kehagias-Sfetsos black hole: derivation notes

The page holds two charts: the black hole of Alex Kehagias and Konstadinos Sfetsos, "The black hole and FRW geometries of non-relativistic gravity", Phys. Lett. B 678, 123 (2009), arXiv:0905.0477 (KS09), and the family of Mu-In Park, "The black hole and cosmological solutions in IR modified Horava gravity", JHEP 09 (2009) 123, arXiv:0905.4480 (P09), which joins it to the black holes of Hong Lü, Jianwei Mei and Christopher Pope, Phys. Rev. Lett. 103, 091301 (2009), arXiv:0904.1595 (LMP09).
Equation numbers are the labels of the arXiv texts, which were read in full.
Both charts are in the signature $(-,+,+,+)$ with factors of $c$ explicit, $x^0 = ct$, and $M$ a length; `kehagias_sfetsos.py` beside this file holds the charts and their checks, and `kehagias_sfetsos_drawings.py` the drawings.

## What the metric is

Petr Hořava's theory, Phys. Rev. D 79, 084008 (2009), arXiv:0901.3775, splits spacetime into a foliation with lapse $N$, shift $N_i$ and spatial metric $g_{ij}$, and takes a kinetic term in the extrinsic curvature with a coupling $\lambda$ and a potential restricted by detailed balance.
KS09 (2.6) add $\mu^4 R^{(3)}$ to Hořava's potential, which breaks detailed balance softly, and let $\Lambda_W \to 0$.
On $ds^2 = -N(r)^2c^2dt^2 + dr^2/f(r) + r^2d\Omega^2$ with zero shift the action reduces to KS09 (3.3), and at $\lambda = 1$ its equations give $N^2 = f$ with KS09 (3.5), $f = 1 + \omega r^2 - \sqrt{r(\omega^2r^3 + 4\omega M)}$, $\omega = 16\mu^2/\kappa^2$.
P09 (2) writes the same term as $\kappa^2\mu^2\omega R^{(3)}/(8(3\lambda - 1))$, which is $\mu^4R^{(3)}$ at $\lambda = 1$ for the same $\omega$, keeps $\Lambda_W$, and reduces the action to P09 (6); its equations (7) at $\lambda = 1$ give P09 (8), $N^2 = f = 1 + (\omega - \Lambda_W)r^2 - \sqrt{r(\omega(\omega - 2\Lambda_W)r^3 + \beta)}$.
P09 names KS09 (3.5) as (8) at $\Lambda_W = 0$ with $\beta = 4\omega M$, his (10), and LMP09's black hole at $\lambda = 1$ as (8) at $\omega = 0$ with $\beta = -\alpha^2/\Lambda_W$, his (9).
So $\omega$ has one meaning on both charts, the inverse area of the soft breaking, and $M$ one meaning, the mass as a length, which Park's chart names only through $\beta = 4\omega M$ at $\Lambda_W = 0$.

Each chart holds the radical as a name $W$ with a declared slope, `HELD` and `RATES` in the module.
The slope is written without $M$ or $\beta$: with $W^2 = \omega^2r^4 + 4\omega Mr$, $4\omega M = (W^2 - \omega^2r^4)/r$ and $dW/dr = (3\omega^2r^4 + W^2)/(2rW)$, and on Park's chart $dW/dr = (3\omega(\omega - 2\Lambda_W)r^4 + W^2)/(2rW)$.
Every printed value is then rational in $r$, $\omega$, $\Lambda_W$ and $W$, among which no relation is left, as Boulware and Deser's page writes its values in $r$, $r_0$ and its own $W$.

## The charts and their sources

- `static`: KS09 (3.5), $ds^2 = -f\,c^2dt^2 + dr^2/f + r^2d\Omega^2$ with $f = 1 + \omega r^2 - W$.
- `park`: P09 (8) in the same form with $f = 1 + (\omega - \Lambda_W)r^2 - W$, for $\Lambda_W \leq 0$, the asymptotically anti-de Sitter case P09 considers below (8).

No source read for the page gives an Eddington-Finkelstein chart of this black hole, and none is printed.
LMP09's black holes at $\lambda \neq 1$ have $N^2 \neq f$ and powers of $r$ that depend on $\lambda$; they are LMP09's family and are left to a page of their own.

## The checks of each chart

`chart_check` holds each chart at points, in thirty digits, and runs beside every property a control, a nearby false statement, that has to fail.

- The field equations: the Euler-Lagrange equations of P09 (6) at $\lambda = 1$, varied by $N$ and by $f$, which are KS09's (3.3) at $\Lambda_W = 0$, vanish on the chart's $f$ with $N = \sqrt f$ at five points outside the horizons. Controls: $f + 1/(10r^3)$ in the equation of $N$, and $N = f$ in the equation of $f$. The reduction of KS09 (2.6) to (3.3) was checked once by hand for the page's research, and the chart is held to the reduced equations the sources print.
- The radical: $W^2$ is the square under it, its derivative is the declared slope, and $df/dr$ written by the slope is the derivative of $f$ written out. Control: the slope with $\omega^2r^4$ in place of $3\omega^2r^4$.
- The Einstein tensor is never a vacuum's: $G^t{}_t = G^r{}_r = (rf' + f - 1)/r^2 = -8\pi\rho$ with $\rho = m'/(4\pi r^2)$ and $m = r(1 - f)/2$, so the effective radial pressure is $-\rho$, and $G^\theta{}_\theta = G^\phi{}_\phi = f''/2 + f'/r$, with $G = c = 1$. Controls: the vacuum, and $\rho$ with $m = r(1 - f)$.
- Static chart: $f(r_\pm) = 0$ for $r_\pm = M(1 \pm \sqrt{1 - 1/(2\omega M^2)})$, KS09 (3.8), and $f = f' = 0$ at $r = M$ when $\omega M^2 = 1/2$; $f > 0$ at every radius on a grid at $\omega M^2 = 0.49$, the naked case of KS09 (3.9), and $f < 0$ somewhere at $0.51$. Controls: $f(M) = 0$ and $f'(M) = 0$ above the extremal hole.
- Static chart, far away: $f = 1 - 2M/r + 2M^2/(\omega r^4) - 4M^3/(\omega^2r^7) + \ldots$, KS09 (3.7) with its next term, at $r = 10^4$ and $10^5$. Control: $f = 1 - 2M/r + O(r^{-7})$.
- Static chart: Schwarzschild's published $g_{tt}$ with $r_s = 2M$ as $\omega \to \infty$, at $\omega = 10^{40}$; no value of $\omega$ reaches it, so the relation is a limit. Control: $\omega = 1$.
- Static chart, the centre: $f \to 1$, so $r = 0$ is timelike, and $Kr^3/(\omega M) \to 81/4$ at $r = 10^{-12}$ and $10^{-16}$, P09 (15). Control: Schwarzschild's 48.
- Park's chart: KS09 (3.5) at $\Lambda_W = 0$, $\beta = 4\omega M$, and LMP09's form P09 (9) at $\omega = 0$, $\beta = -\alpha^2/\Lambda_W$; far away $f = 1 + (a - b)r^2 - \beta/(2br) + \beta^2/(8b^3r^4) + \ldots$ with $a = \omega - \Lambda_W$ and $b = \sqrt{\omega(\omega - 2\Lambda_W)}$; $f \to 1$ at the centre. Controls: $\beta = 2\omega M$, a wrong $\beta$ at $\omega = 0$, and the expansion without its $1/r$ term.

## The Kretschmann scalar

For any $f$ of this form $K = f''^2 + 4f'^2/r^2 + 4(1 - f)^2/r^4$, the squares of the three distinct components $R^{tr}{}_{tr} = -f''/2$, $R^{t\theta}{}_{t\theta} = -f'/(2r)$ and $R^{\theta\phi}{}_{\theta\phi} = (1 - f)/r^2$.
Near the centre $f = 1 - 2\sqrt{\omega M}\,r^{1/2} + \omega r^2 + \ldots$, so the three squares give $(1/4 + 4 + 16)\,\omega M/r^3 = 81\omega M/(4r^3)$, P09 (15), which diverges more slowly than Schwarzschild's $48M^2/r^6$.
The static chart's printed $K$ factors to 188 characters; Park's expands to 26 terms and 802, so its chart writes the three squares by hand, with $f' = -(W^2 - 4ar^2W + 3br^4)/(2rW)$ and $f'' = (W^4 + 8ar^2W^3 - 18br^4W^2 + 9b^2r^8)/(4r^2W^3)$ for $a = \omega - \Lambda_W$ and $b = \omega(\omega - 2\Lambda_W)$, about 380 characters, which the printer reads back against the computed scalar.

## The drawings

`kehagias_sfetsos_drawings.py` draws the static chart at $\omega M^2 = 5/8$ in units of $M$, where $r_\pm = M(1 \pm 1/\sqrt5)$, $r_+ = 1.447M$ and $r_- = 0.553M$, and the surface gravities are $\kappa_\pm = \omega|r_\pm - M|/(1 + \omega r_\pm^2)$, since $W = 1 + \omega r^2$ on a horizon; their ratio, 1.94, keeps the region inside $r_-$ clear of $r = 0$ in the conformal diagram.
The tortoise coordinate $r_* = \int_0^r dr/f$ has no closed form, since $1/f = (1 + \omega r^2 + W)/(2\omega(r - r_+)(r - r_-))$ holds the radical; it is $r + A_+\ln|r/r_+ - 1| + A_-\ln|r/r_- - 1| + h(r)$ with $A_\pm = 1/f'(r_\pm)$ and $h$ found by quadrature on a table to $r = 100M$, with nodes spaced by factors of 1.1 near the centre, where $1/f = 1 + 2\sqrt{\omega Mr} + \ldots$, and beyond as Schwarzschild's, whose $1/f$ differs from this one by about $2M^2/(\omega r^4)$.
$f(0) = 1$, so $r_*(0) = 0$ and the conformal diagram is Reissner and Nordström's tower with $r = 0$ on the vertical lines $X = \pi/2$, drawn as a singularity, where the Kretschmann scalar diverges as $81\omega M/(4r^3)$.
The embedding diagrams take the moment $t = 0$ outside $r_+$ and inside $r_-$, with $dz/dr = \sqrt{1/f - 1}$, real since $\omega r^2 \leq W$; near the centre $z$ rises as $r^{5/4}$, so the inside sheets carry knots down to $2^{-20}M$ and are written to $10^{-11}$ of their size.
Park's chart is drawn in its own letters, in units of $1/\sqrt\omega$, at $\Lambda_W = -\omega/5$ and $\beta = 5\sqrt\omega$, with horizons at $r = 0.224$ and $1.756$; it is another spacetime than the static hole, so its diagram carries none of the hole's moments (`exceptions/kehagias_sfetsos.json`).
The curvature figure sets both published scalars of the static chart beside Schwarzschild's with $r_s = 2M$; the Ricci scalar, $15\sqrt{\omega M}/(2r^{3/2})$ near the centre, changes sign once, where $3\omega^2r^4 + 6\omega r^2W = 5W^2$, at $r = 1.62M$.
