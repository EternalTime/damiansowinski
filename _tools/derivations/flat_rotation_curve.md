# Halos of a flat rotation curve: derivation notes

The page holds ten charts of static, spherically symmetric spacetimes whose circular orbits share one speed $v$, a fraction of the speed of light, so that $g_{tt} = -N^2$ with $N = (r/r_0)^{v^2}$ in the areal radius $r$.
`flat_rotation_curve.py` beside this file holds the charts and their checks, and `flat_rotation_curve_drawings.py` the drawings.
The letters are the page's: $l = 2v^2$, $\kappa_0 = 8\pi G$, and $\alpha = 2v^2$ or $v^2$ of the sources are written in $v$, and $k$, $L$, $r_b$ and $r_c$ stand for constants that would otherwise share a letter with a curvature scalar or with each other.

## The charts and their sources

- `any_halo`: U. Nucamendi, M. Salgado, and D. Sudarsky, Phys. Rev. D 63, 125016 (2001), gr-qc/0011049, eqs. (1), (15), and (21); T. Matos, D. Núñez, F. S. Guzmán, and E. Ramírez, Gen. Relativ. Gravit. 34, 283 (2002), astro-ph/0005528, eq. (76).
  The mass function is free.
- `scalar_field`: T. Matos, F. S. Guzmán, and D. Núñez, Phys. Rev. D 62, 061301 (2000), astro-ph/0003398, eqs. (9) and (14) to (17).
  The field equations are $R_{\mu\nu} = \kappa_0(\partial_\mu\Phi\,\partial_\nu\Phi + g_{\mu\nu}V)$, with $V = -l/(\kappa_0(2 - l)r^2)$ and $\Phi = \sqrt{l/\kappa_0}\ln r + \Phi_0$.
  Their (17) prints the potential without the $1/\kappa_0$ of (14), and the effective pressure they print last has the denominator $1 - (v^\varphi)^2$ where their (20) is $1 - (v^\varphi)^4$.
- `proper_distance`: their (18).
- `scalar_constant`: the general solution printed after their (14), with their $C$ written $C\,r_0^{2 + 2v^2}$.
  The potential is the same function of $r$ for every $C$, and $\kappa_0r^2(\partial_r\Phi)^2 = 2(v^2 + (1 + 2v^2)q)/(1 + q)$, so the field is a logarithm at $C = 0$ alone.
  K. K. Nandi, I. Valitov, and N. G. Migranov, Phys. Rev. D 80, 047301 (2009), arXiv:0907.4016, print its density, their (6), which the check holds.
- `perfect_fluid`: Nucamendi, Salgado, and Sudarsky's (31), and Matos and coauthors' (58) to (60).
  The former print the ratio of pressure to density as $v^2/(4 - 2v^2)$, half of what their own pressure and density give.
- `fluid_constant`: Matos and coauthors' (55) to (57), $g_{rr} = b/(2(1 - A_0r^{b/a}))$ with $b = 2(1 + 2v^2 - v^4)$, $a = 1 + v^2$, and $A_0 = \tfrac{1}{2}bL^{-b/a}$; F. Rahaman and coauthors, Phys. Lett. B 694, 10 (2010), arXiv:1009.3572, eq. (9), and Tolman's solution V.
- `conformal`: N. Dadhich, gr-qc/9605002, eqs. (3) and (4), with $n = -v^2/(1 - v^2)$; the fluid has $k^2 = 1 + 2n(n - 2)$, his (5), which is $(1 + 2v^2 - v^4)/(1 - v^2)^2$.
  Any constant $g_{rr}$ is $k^2(1 - v^2)^2$, with $r = \Omega\rho$.
- `conformally_flat`: M. D. Roberts, Gen. Relativ. Gravit. 36, 2423 (2004), astro-ph/0209456, eqs. (34), (36), and (38).
- `averaged_pressure`: S. Sengupta, Nucl. Phys. B 1029, 117546 (2026), arXiv:2404.13118, eqs. (5) to (8), with $\alpha = v^2$.
- `newtonian`: Nucamendi, Salgado, and Sudarsky's (30) inside its edge, $\alpha = 2v^2$.
  They find it to first order in $v^2$; the chart is the exact metric they print, and its stress is exact too.

Not charted: S. Bharadwaj and S. Kar's and K.-Y. Su and P. Chen's halos, and C. G. Böhmer, T. Harko, and F. S. N. Lobo's, which are printed to first order; M. K. Mak and T. Harko's, whose radius is a parameter and whose orbits share a speed far away alone; Y.-K. Lim's black hole, arXiv:1903.01645, eq. (6), whose orbits do the same, and whose family is live as `dilaton_unusual_asymptotics`, of which the scalar field halo is the zero mass case; Matos and coauthors' vacuum, their (48), which is Levi-Civita's.

## The stress

With $g_{rr}$ the constant $a$, $8\pi G = c = 1$,

$$\rho = \frac{a - 1}{ar^2},\qquad P_r = \frac{1 + 2v^2 - a}{ar^2},\qquad P_\theta = \frac{v^4}{ar^2},$$

$$\mathcal{R} = \frac{2(a - 1 - v^2 - v^4)}{ar^2},\qquad K = \frac{4(a^2 - 2a + v^8 - 2v^6 + 3v^4 + 1)}{a^2r^4}.$$

The scalar field has $a = 1 - v^4$, a negative density, and $\rho + P_\theta = 0$, so the weak and dominant energy conditions fail, and the null and strong ones hold.
The perfect fluid has $a = 1 + 2v^2 - v^4$, the halo with no pressure along the radius $a = 1 + 2v^2$, the conformally flat halo $a = (1 - v^2)^2$, and the halo with $P_r + 2P_\theta = 3w\rho$ has $a = 1 + 2v^2(1 + v^2)/(1 + 3w)$.
Every one has a curvature singularity at $r = 0$, and $g_{tt}$ grows without limit, so none is asymptotically flat.
Light crosses a halo with $a$ constant as it crosses the global monopole of deficit $1 - (1 - v^2)^2/a$, to which it is conformal, and bends by $\pi(\sqrt a/(1 - v^2) - 1)$.

## The checks

`chart_check` in `flat_rotation_curve.py` runs in `print_charts.py` before anything is written, in forty digits at three speeds and three or four radii, independently of the printed tensors.
Every chart has circular orbits of speed $v$, read from its Christoffel symbols.
Each chart is held to its source's line element and to its source's stress.
The scalar charts are held to $R_{\mu\nu} = \kappa_0(\partial_\mu\Phi\,\partial_\nu\Phi + g_{\mu\nu}V)$ and to the wave equation, `proper_distance` to `scalar_field` pulled back, `conformal` to every constant $g_{rr}$, and `newtonian` to Schwarzschild's $g_{tt}$ and $g_{rr}$ at its edge.
The Weyl tensor of `conformally_flat` vanishes slot by slot, and that of `conformal` at $k = 1$.

The printed values are rational in the names a chart declares: $N$ or $\Omega$, and $q$ or $Z$, with their slopes declared.

## The drawings

Everything is drawn at $v = 1/2$, far above the speed $10^{-3}$ of a galaxy, so that the curvature can be seen.

The spacetime diagram of each chart is its plane of $t$ and the radius.
A radial ray moves at $dr/d(ct) = N/\sqrt{g_{rr}}$, so the cones close on the centre of every halo but `scalar_constant`, where $g_{rr}$ vanishes there as $r^{2 + 2v^2}$ and the cones open.
`any_halo` is drawn with the mass function $m = v^2r/(1 + 2v^2) = r/6$ of no pressure along the radius.
`fluid_constant` is drawn out to its largest sphere and `averaged_pressure` from its smallest, where $Z = 0$.

Three conformal diagrams are drawn.
With $g_{rr}$ constant $r_* \propto r^{1 - v^2}$, zero at the centre and without bound far away, so the plane is half of Minkowski's and the diagram his triangle with a timelike singular centre; one view stands for every such halo, and the maps of three of them are checked.
`scalar_constant` has the same triangle, since $r_*$ is finite at its centre.
The halo that ends at $r_b$ is joined to Schwarzschild's exterior of $r_s = 2v^2r_b = r_b/2$, where $g_{tt}$ and $g_{rr}$ are continuous and their first derivatives jump.
The perfect fluid with a constant goes on past its largest sphere into a mirror image of itself, since $N$ and $r$ are even in the proper distance from it, and $r_*$ from each singular centre to that sphere is finite, so the diagram is a strip between two timelike singular lines, faded above and below.

Eight embedding diagrams draw the equatorial plane at one $t$.
A constant $g_{rr}$ makes a cone, in flat space where $g_{rr} > 1$ and in Minkowski space where $g_{rr} < 1$: the scalar field's has the slope $v^2$ there, and its circles are longer than $2\pi$ times the distance from the centre, the surplus of angle.
`scalar_constant` lies in Minkowski space whole, and approaches a light cone toward the centre, so it is drawn from $r = r_0/2$ out.
The slope of the halo's cone at $r_b$ is that of Flamm's paraboloid of $r_s = r_b/2$, so the two meet with one tangent.

The curvature figure draws the stored Kretschmann and Ricci scalars of the scalar field halo beside the perfect fluid's, and of the halo that ends at $r_b$ with Schwarzschild's $K$ outside.

The moment of each embedding is marked on the diagrams of its own halo, and `exceptions/flat_rotation_curve.json` states why it is on no other.
