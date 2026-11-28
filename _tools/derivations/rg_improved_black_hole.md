# The Bonanno-Reuter black hole: derivation notes

The page holds six charts of the black hole improved by the renormalisation group, of Alfio Bonanno and Martin Reuter, "Renormalization group improved black hole spacetimes", Phys. Rev. D 62, 043008 (2000), hep-th/0002196 (BR1), and "Spacetime structure of an evaporating black hole in quantum gravity", Phys. Rev. D 73, 083005 (2006), hep-th/0602159 (BR2), and of Martin Reuter and Erick Tuiran, "Quantum gravity effects in the Kerr spacetime", Phys. Rev. D 83, 044041 (2011), arXiv:1009.3528 (RT), each read from the arXiv TeX source.
Equation numbers are the labels of those sources.
Every chart is in the signature $(-,+,+,+)$; `rg_improved_black_hole.py` beside this file holds the charts and their checks, and `rg_improved_black_hole_drawings.py` the drawings.

## What the metric is

BR1 take Schwarzschild's metric and put a function of the radius in place of Newton's constant.
Their running constant is $G(k) = G_0/(1 + \omega G_0k^2)$ in units $\hbar = c = 1$, and the wave number is set at $k = \xi/d(r)$, so that $G(r) = G_0d^2/(d^2 + \tilde\omega G_0)$ with $\tilde\omega = \omega\xi^2$.
With $d^2 = r^3/(r + \gamma G_0M)$ it is their (3.17), $G(r) = G_0r^3/\left(r^3 + \tilde\omega G_0(r + \gamma G_0M)\right)$, and the metric is (4.1) with (4.4).
No field equations are stated for it: below (4.2) they write that $f(r)$ is not constrained by any field equation.
The page writes $m = G_0M/c^2$ and $\sigma^2 = \tilde\omega\ell_P^2$, so that $f = 1 - 2mr^2/\left(r^3 + \sigma^2(r + \gamma m)\right)$.
The letter $\sigma$ stands for the length since $\ell$ is the length of Hayward's core, which the Related entries name.
BR1 take $\gamma = 9/2$ and $\tilde\omega = 118/(15\pi)$, so $\sigma = 1.58\,\ell_P$.

## The charts and their sources

- `static`: BR1 (4.1) and (4.4), any $\gamma \ge 0$.
- `eddington_finkelstein_ingoing`: BR2 (2.2), $ds^2 = -f\,dv^2 + 2\,dv\,dr + r^2d\Omega^2$ with $v = ct + r_*$; BR2 write it for any $G(r)$ and use $\gamma = 0$, and the page keeps $\gamma$ general.
- `evaporating`: BR2 (2.4) with their $G(r) = G_0r^2/(r^2 + \sigma^2)$, the case $\gamma = 0$, and the mass a function $m(v)$.
- `near_horizon`: BR1 (rb1) to (rb3), the metric next to the one horizon of the hole of the critical mass, with $L = G_0M_{\rm AdS}$, $L^{-2} = f''(r_c)/2$.
- `rotating`: RT (3.1) to (3.4), Kerr's metric in Boyer and Lindquist's coordinates with $G_0$ replaced by $G(r)$, for any $G(r)$; the mass function $\mu = mG/G_0$ stands free and the convention states the case RT use at $d = r$.
- `rotating_ingoing`: RT (3.19) to (3.21), the same in the advanced time and the angle along the ingoing principal rays.

The sources give no outgoing chart, no Kruskal chart, and no chart of the improved hole with the cosmological constant running that this page needs, so none is printed.

## The horizons and the critical mass

With $x = r/m$ and $\Omega = \sigma^2/m^2$, $(r^3 + \sigma^2(r + \gamma m))f = m^3B(x)$, $B = x^3 - 2x^2 + \Omega x + \gamma\Omega$, BR1 (4.6).
$B$ has two positive roots, one double root, or none as $\Omega$ is below, at, or above

$$\Omega_c = \tfrac{1}{8}(9\gamma + 2)\sqrt{\gamma + 2}\sqrt{9\gamma + 2} - \tfrac{27}{8}\gamma^2 - \tfrac{9}{2}\gamma + \tfrac{1}{2},\qquad x_c = \tfrac{1}{4}\sqrt{\gamma + 2}\sqrt{9\gamma + 2} - \tfrac{3}{4}\gamma + \tfrac{1}{2},$$

BR1 (4.11) and (4.14a).
At $\gamma = 9/2$ these are $0.2041$ and $1.2802$, so $m_c = 2.21\,\sigma = 3.50\,\ell_P$ and $r_c = 4.48\,\ell_P$; at $\gamma = 0$ both are $1$.
The radius of the anti-de Sitter factor is $4.67\,\ell_P$ at $\gamma = 9/2$ and $\sqrt{2}\,r_c$ at $\gamma = 0$.
The temperature of BR1 (6.8), $T = \frac{\hbar c^3}{8\pi k_BG_0M}\left[1 - \Omega/x_+^2 - 2\gamma\Omega/x_+^3\right]$, is $f'(r_+)/4\pi$, vanishes at the critical mass, and is greatest at $1.29$ times it at $\gamma = 9/2$ and at $1.27$ times it at $\gamma = 0$.

## The centre and the stress tensor

For $\gamma > 0$, $f = 1 - 2r^2/(\gamma\sigma^2) + O(r^3)$, so $R(0) = 24/(\gamma\sigma^2)$ and $K(0) = 96/(\gamma\sigma^2)^2$, those of de Sitter space with $\Lambda = 6/(\gamma\sigma^2)$.
For $\gamma = 0$, $f = 1 - 2mr/\sigma^2 + \dots$, so $R \approx 12m/(\sigma^2r)$ and $K \approx 32m^2/(\sigma^4r^2)$.
Read through Einstein's equations, $8\pi G_0T^\mu{}_\nu/c^4 = G^\mu{}_\nu$, the static metric has, with $D = r^3 + \sigma^2(r + \gamma m)$,

$$-G^t{}_t = -G^r{}_r = \frac{2\sigma^2m(2r + 3\gamma m)}{D^2},\qquad G^\theta{}_\theta = \frac{2\sigma^2m\left(3r^4 + 6\gamma mr^3 - \sigma^2r^2 - 3\gamma\sigma^2mr - 3\gamma^2\sigma^2m^2\right)}{D^3}.$$

The evaporating chart adds $G^r{}_v = 2r\,\partial_vm/(r^2 + \sigma^2)$, BR2 (2.5).

## Slips in the founding article, kept off the page

Found by computing each equation again: (5.9) has $M^3$ where $M^2$ is wanted; (5.7a) lacks its last term, and the inequality it states at $\gamma = 0$ runs the other way; (8.7c) has $1/144$ where $1/3$ is wanted; and the value $\Lambda_{\rm eff} \approx 0.06\,m_P^2$ at (4.25) is $0.53\,m_P^2$ by $6/(\gamma\tilde\omega)$.
The exponent Platania prints in 2019 has $l_{\rm cr}$ to the first power where the dimension wants the square of a length.

## The checks

Each chart is checked apart from its printed tensors, in `rg_improved_black_hole.chart_check`, at points in thirty digits and with no symbolic simplification.

- `static` and `eddington_finkelstein_ingoing`: the Einstein tensor above in every slot; the density $2\mu'/r^2$ and the transverse pressure $-\mu''/r$ of $\mu = mG/G_0$; $f$ at the centre and far away, BR1 (4.4a); $f = f' = 0$ at the critical mass for three values of $\gamma$; Hayward's published metric at $\sigma^2 = 2\ell^2/\gamma$ and $\gamma = 10^{30}$; Schwarzschild's at $\sigma = 0$; and the ingoing chart is the static one pulled back by $c\,dt = dv - dr/f$.
- `evaporating`: BR2 (2.5) in every slot for a mass that varies, and $g^{rr} = 0$ at $m \pm \sqrt{m^2 - \sigma^2}$.
- `near_horizon`: $f$ of the static chart at the critical mass is $(r - r_c)^2/L^2$ next to $r_c$; $G^t{}_t = -1/r_c^2$ and $G^\theta{}_\theta = 1/L^2$; $r_c = 4.484184\,\ell_P$ and $L = 4.674351\,\ell_P$ at $\gamma = 9/2$, and $L = \sqrt{2}\,r_c$ at $\gamma = 0$.
- `rotating`: Kerr's published metric at $\mu = GM/c^2$ in every slot; $R = (2r\mu'' + 4\mu')/\Sigma$ and $G^r{}_r = -2r^2\mu'/\Sigma^2$ with $\Sigma = r^2 + a^2\cos^2\theta$ for $\mu = mr^2/(r^2 + \sigma^2)$; and the static chart's $g_{tt}$ at $a = 0$ and $\gamma = 0$.
- `rotating_ingoing`: the rotating chart pulled back by RT's (3.19) and (3.20).

`verify_metrics.py --metric rg_improved_black_hole` checks every printed value of the six charts against sympy and the dimensions of every term; it took 19 seconds on 28 November 2026, and the six charts printed in 30.
The two rotating charts print with $\mu$ free, each value grouped by $\mu$, $\partial_r\mu$ and $\partial_r^2\mu$, in 13 and 14 seconds.

## The drawings

- The static hole is drawn at $\gamma = 9/2$ and $\sigma = 7m/20$, the one value of $\Omega$ with three rational roots whose sum $x_+ + x_-$ has a denominator below $400$: $B = (x - \frac{7}{4})(x - \frac{7}{10})(x + \frac{9}{20})$ at $\Omega = 49/400$, a mass $1.29$ times the critical one.
  $1/f = 1 + 2mr^2/\left((r - r_+)(r - r_-)(r - r_0)\right)$ has three simple poles of residues $1/f'(r_i) = \frac{175}{66}m$, $-\frac{56}{69}m$ and $\frac{81}{506}m$, so
  $$r_* = r + \tfrac{175}{66}m\ln\left|1 - \tfrac{4r}{7m}\right| - \tfrac{56}{69}m\ln\left|1 - \tfrac{10r}{7m}\right| + \tfrac{81}{506}m\ln\left(1 + \tfrac{20r}{9m}\right),$$
  zero at $r = 0$, and $\kappa_+ = 33/175m$, $\kappa_- = 69/112m$.
- The evaporating hole is drawn at $\gamma = 0$ in units of $\sigma$ with $m(v) = \sigma + \sigma/\sqrt{1 + (v/6\sigma)^2}$ for $v > 0$ and $2\sigma$ before.
  In BR2's critical regime $L \propto (M^2 - M_c^2)^2$ and $M - M_c$ vanishes as $1/v$, their (2.8b) and (duenove), and this profile has that tail, with a continuous slope at $v = 0$; its rate is chosen so that the fall shows within a few $\sigma$.
  The event horizon is the outgoing ray followed back from the outer apparent horizon at $v = 4000\,\sigma$, where the two are a thousandth of $\sigma$ apart; outgoing rays beside it run together backward in $v$.
- The throat is drawn at $r_c = 0.959317\,L$, the ratio at $\gamma = 9/2$.
- The rotating hole is drawn at $\mu = mr^2/(r^2 + \sigma^2)$, $a = 10m/17$ and $\sigma = 3\sqrt{2}m/17$, where $(r^2 + a^2)(r^2 + \sigma^2) - 2mr^3 = (r - \frac{30}{17}m)(r - \frac{6}{17}m)(r^2 + \frac{2}{17}mr + \frac{10}{289}m^2)$, so the horizons are $1.765\,m$ and $0.353\,m$ and Kerr's of the same spin are $1.809\,m$ and $0.191\,m$.
  The embedding program expands its slice about each horizon exactly, and it did not finish in six minutes about the radical roots of a quartic without a rational one, as at $\sigma = 7m/20$ and $a = 3m/5$.
  On the axis $dr_*/dr = (r^2 + a^2)/\Delta$ is $1$ plus four simple poles, two of them complex.

- Spacetime diagrams: one for each chart, the two rotating ones on the axis, which is totally geodesic.
- Conformal diagrams: the static hole's tower of regions, Reissner and Nordström's with $r = 0$ a regular centre on $X = \pm\pi/2$, once for the static chart and once for the ingoing one; and the wedge of two dimensional anti-de Sitter space the near horizon chart covers.
  The evaporating hole's mass function is free, so its global completion is not determined and no conformal diagram of it is drawn, as for the generalised Vaidya spacetime.
  The rotating hole's running constant is stated for $r \ge 0$ alone, and the sources give no continuation through the disc $r = 0$, so its tower is not drawn.
- Embedding diagrams: the equator of the static hole outside $r_+$ and inside $r_-$, where $0 < f < 1$ and flat space holds it; a movie of the evaporating hole on slices of constant $v - r$, on which the metric is $\left(1 + 2mr/(r^2 + \sigma^2)\right)dr^2 + r^2d\phi^2$ and $dz/dr = \sqrt{2mr/(r^2 + \sigma^2)}$, checked frame by frame against a quadrature; the cylinder of the throat, $z = L\ln(\rho/L)$; and the equator of the rotating hole outside $r_+$, its circles of circumference $2\pi\sqrt{g_{\phi\phi}}$.
- Curvature figure: both stored scalars of the static chart against $r$ beside Schwarzschild's of the same mass, at $\gamma = 9/2$, where both are finite at the centre, and at $\gamma = 0$, where both diverge.
